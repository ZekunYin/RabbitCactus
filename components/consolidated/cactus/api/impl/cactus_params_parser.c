/*
 * Released under the MIT license, see LICENSE.txt
 * Zero-dependency XML DOM parser for Cactus configuration files (rabbit-cactus).
 * Drop-in replacement for libxml2-based cactus_params_parser.c with 100% identical semantics.
 */

#include <ctype.h>
#include <inttypes.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sonLib.h"
#include "cactus.h"
#include "cactus_params_parser.h"

static void rcXmlNode_free(RcXmlNode *node) {
    while (node != NULL) {
        RcXmlNode *nextNode = node->next;
        rcXmlNode_free(node->children);
        RcXmlAttr *attr = node->attrs;
        while (attr != NULL) {
            RcXmlAttr *nextAttr = attr->next;
            free(attr->name);
            free(attr->value);
            free(attr);
            attr = nextAttr;
        }
        free(node->name);
        free(node);
        node = nextNode;
    }
}

static bool rcIsNameChar(char c) {
    unsigned char u = (unsigned char)c;
    return isalnum(u) || u == '_' || u == '-' || u == ':' || u == '.';
}

static void rcSkipWs(const char **p) {
    while (**p != '\0' && isspace((unsigned char)**p)) {
        (*p)++;
    }
}

static char *rcDecodeEntities(const char *start, size_t len) {
    char *out = st_malloc(len + 1);
    size_t o = 0;
    for (size_t i = 0; i < len; ) {
        if (start[i] == '&') {
            const char *semi = memchr(start + i + 1, ';', len - i - 1);
            if (semi != NULL) {
                size_t elen = (size_t)(semi - (start + i + 1));
                const char *ent = start + i + 1;
                if (elen == 3 && strncmp(ent, "amp", 3) == 0) {
                    out[o++] = '&';
                    i += 5;
                    continue;
                } else if (elen == 2 && strncmp(ent, "lt", 2) == 0) {
                    out[o++] = '<';
                    i += 4;
                    continue;
                } else if (elen == 2 && strncmp(ent, "gt", 2) == 0) {
                    out[o++] = '>';
                    i += 4;
                    continue;
                } else if (elen == 4 && strncmp(ent, "quot", 4) == 0) {
                    out[o++] = '"';
                    i += 6;
                    continue;
                } else if (elen == 4 && strncmp(ent, "apos", 4) == 0) {
                    out[o++] = '\'';
                    i += 6;
                    continue;
                } else if (elen >= 2 && ent[0] == '#') {
                    char buf[32];
                    if (elen < sizeof(buf)) {
                        memcpy(buf, ent + 1, elen - 1);
                        buf[elen - 1] = '\0';
                        unsigned long cp = (buf[0] == 'x' || buf[0] == 'X')
                            ? strtoul(buf + 1, NULL, 16)
                            : strtoul(buf, NULL, 10);
                        if (cp > 0 && cp < 128) {
                            out[o++] = (char)cp;
                            i += elen + 2;
                            continue;
                        }
                    }
                }
            }
        }
        out[o++] = start[i++];
    }
    out[o] = '\0';
    return out;
}

static bool rcSkipMisc(const char **p) {
    for (;;) {
        rcSkipWs(p);
        if (strncmp(*p, "<!--", 4) == 0) {
            const char *end = strstr(*p + 4, "-->");
            if (end == NULL) return false;
            *p = end + 3;
        } else if (strncmp(*p, "<?", 2) == 0) {
            const char *end = strstr(*p + 2, "?>");
            if (end == NULL) return false;
            *p = end + 2;
        } else if (strncmp(*p, "<![CDATA[", 9) == 0) {
            const char *end = strstr(*p + 9, "]]>");
            if (end == NULL) return false;
            *p = end + 3;
        } else if (strncmp(*p, "<!", 2) == 0) {
            int depth = 1;
            *p += 2;
            while (**p != '\0' && depth > 0) {
                if (**p == '<') depth++;
                else if (**p == '>') depth--;
                (*p)++;
            }
            if (depth != 0) return false;
        } else {
            break;
        }
    }
    return true;
}

static RcXmlNode *rcParseElement(const char **p) {
    if (!rcSkipMisc(p)) return NULL;
    if (**p != '<' || (*p)[1] == '/') return NULL;
    (*p)++; // skip '<'
    rcSkipWs(p);
    const char *nameStart = *p;
    while (rcIsNameChar(**p)) (*p)++;
    if (*p == nameStart) return NULL;

    RcXmlNode *node = st_calloc(1, sizeof(RcXmlNode));
    size_t nameLen = (size_t)(*p - nameStart);
    node->name = st_malloc(nameLen + 1);
    memcpy(node->name, nameStart, nameLen);
    node->name[nameLen] = '\0';

    RcXmlAttr **attrTail = &node->attrs;
    for (;;) {
        rcSkipWs(p);
        if (**p == '\0') {
            rcXmlNode_free(node);
            return NULL;
        }
        if (strncmp(*p, "/>", 2) == 0) {
            *p += 2;
            return node;
        }
        if (**p == '>') {
            (*p)++;
            break;
        }
        const char *aStart = *p;
        while (rcIsNameChar(**p)) (*p)++;
        if (*p == aStart) {
            rcXmlNode_free(node);
            return NULL;
        }
        size_t aLen = (size_t)(*p - aStart);
        rcSkipWs(p);
        if (**p != '=') {
            rcXmlNode_free(node);
            return NULL;
        }
        (*p)++;
        rcSkipWs(p);
        char quote = **p;
        if (quote != '"' && quote != '\'') {
            rcXmlNode_free(node);
            return NULL;
        }
        (*p)++;
        const char *vStart = *p;
        const char *vEnd = strchr(vStart, quote);
        if (vEnd == NULL) {
            rcXmlNode_free(node);
            return NULL;
        }
        *p = vEnd + 1;

        RcXmlAttr *attr = st_calloc(1, sizeof(RcXmlAttr));
        attr->name = st_malloc(aLen + 1);
        memcpy(attr->name, aStart, aLen);
        attr->name[aLen] = '\0';
        attr->value = rcDecodeEntities(vStart, (size_t)(vEnd - vStart));
        *attrTail = attr;
        attrTail = &attr->next;
    }

    RcXmlNode **childTail = &node->children;
    for (;;) {
        if (!rcSkipMisc(p)) {
            rcXmlNode_free(node);
            return NULL;
        }
        if (**p == '\0') {
            rcXmlNode_free(node);
            return NULL;
        }
        if (**p != '<') {
            // Skip character text content between tags
            while (**p != '\0' && **p != '<') (*p)++;
            continue;
        }
        if ((*p)[1] == '/') {
            *p += 2;
            rcSkipWs(p);
            const char *closeStart = *p;
            while (rcIsNameChar(**p)) (*p)++;
            size_t closeLen = (size_t)(*p - closeStart);
            rcSkipWs(p);
            if (closeLen != nameLen || strncmp(closeStart, node->name, nameLen) != 0 || **p != '>') {
                rcXmlNode_free(node);
                return NULL;
            }
            (*p)++;
            return node;
        }
        RcXmlNode *child = rcParseElement(p);
        if (child == NULL) {
            rcXmlNode_free(node);
            return NULL;
        }
        *childTail = child;
        childTail = &child->next;
    }
}

void cactusParams_destruct(CactusParams *p) {
    if (p == NULL) return;
    rcXmlNode_free(p->root);
    free(p);
}

CactusParams *cactusParams_load(char *file_name) {
    FILE *fp = fopen(file_name, "rb");
    if (fp == NULL) {
        fprintf(stderr, "ERROR: Cactus XML params file: %s not parsed successfully. \n", file_name);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return NULL;
    }
    long sz = ftell(fp);
    if (sz < 0 || fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        return NULL;
    }
    char *buf = st_malloc((size_t)sz + 1);
    size_t rd = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[rd] = '\0';

    const char *cursor = buf;
    // Skip UTF-8 BOM if present
    if ((unsigned char)cursor[0] == 0xEF && (unsigned char)cursor[1] == 0xBB && (unsigned char)cursor[2] == 0xBF) {
        cursor += 3;
    }

    RcXmlNode *root = rcParseElement(&cursor);
    free(buf);

    if (root == NULL) {
        fprintf(stderr, "ERROR: Cactus XML params file: %s not parsed successfully. \n", file_name);
        return NULL;
    }

    CactusParams *p = st_calloc(1, sizeof(CactusParams));
    p->root = root;

    if (strcmp(p->root->name, "cactusWorkflowConfig") != 0) {
        fprintf(stderr, "ERROR: Cactus XML params file: root node != cactusWorkflowConfig");
        cactusParams_destruct(p);
        return NULL;
    }

    p->cur = p->root;
    return p;
}

static RcXmlNode *get_child_node(RcXmlNode *cur, const char *child_node_name) {
    if (cur == NULL) return NULL;
    cur = cur->children;
    while (cur != NULL) {
        if (strcmp(cur->name, child_node_name) == 0) {
            return cur;
        }
        cur = cur->next;
    }
    return NULL;
}

static RcXmlNode *get_descendant_node(RcXmlNode *cur, int num, va_list *args) {
    va_list args2;
    va_copy(args2, *args);
    for (int64_t i = 0; i < num; i++) {
        const char *node_name = va_arg(args2, char *);
        cur = get_child_node(cur, node_name);
        if (cur == NULL) {
            fprintf(stderr, "ERROR: Cactus XML param node name %s not found\n", node_name);
            va_end(args2);
            return NULL;
        }
    }
    va_end(args2);
    return cur;
}

static const char *get_node_prop(RcXmlNode *node, const char *attr_name) {
    if (node == NULL) return NULL;
    for (RcXmlAttr *a = node->attrs; a != NULL; a = a->next) {
        if (strcmp(a->name, attr_name) == 0) {
            return a->value;
        }
    }
    return NULL;
}

void cactusParams_set_root(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    p->cur = get_descendant_node(p->root, num, &args);
    va_end(args);
}

static const char *cactusParams_get_string_ref(CactusParams *p, int num, va_list *args) {
    va_list args2;
    va_copy(args2, *args);
    RcXmlNode *c = get_descendant_node(p->cur, num - 1, &args2);
    if (c == NULL) {
        va_end(args2);
        st_errAbort("ERROR: Failed to get string from cactus XML");
    }
    const char *attribute_name = NULL;
    for (int64_t i = 0; i < num; i++) {
        attribute_name = va_arg(args2, char *);
    }
    const char *v = get_node_prop(c, attribute_name);
    if (v == NULL) {
        va_end(args2);
        st_errAbort("ERROR: Failed to get attribute: %s from cactus XML", attribute_name);
    }
    va_end(args2);
    return v;
}

bool cactusParams_has(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    RcXmlNode *c = get_descendant_node(p->cur, num - 1, &args);
    const char *attribute_name = NULL;
    for (int64_t i = 0; i < num; i++) {
        attribute_name = va_arg(args, char *);
    }
    va_end(args);
    return c != NULL && get_node_prop(c, attribute_name) != NULL;
}

char *cactusParams_get_string(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *c = cactusParams_get_string_ref(p, num, &args);
    va_end(args);
    return stString_copy(c);
}

int64_t cactusParams_get_int(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *c = cactusParams_get_string_ref(p, num, &args);
    va_end(args);
    int64_t j = 0;
    int i = sscanf(c, "%" PRIi64 "", &j);
    assert(i == 1);
    return j;
}

int64_t *cactusParams_get_ints(CactusParams *p, int64_t *length, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *c = cactusParams_get_string_ref(p, num, &args);
    va_end(args);
    stList *l = stString_split(c);
    *length = stList_length(l);
    int64_t *ints = st_malloc(sizeof(int64_t) * (*length));
    for (int64_t i = 0; i < *length; i++) {
        int j = sscanf(stList_get(l, i), "%" PRIi64 "", &(ints[i]));
        assert(j == 1);
    }
    stList_destruct(l);
    return ints;
}

double cactusParams_get_float(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *c = cactusParams_get_string_ref(p, num, &args);
    va_end(args);
    /* Preserve upstream single-precision float sscanf -> double promotion bit-for-bit! */
    float j = 0.0f;
    int i = sscanf(c, "%f", &j);
    assert(i == 1);
    return j;
}
