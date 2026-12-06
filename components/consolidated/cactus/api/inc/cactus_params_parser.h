/*
 * Released under the MIT license, see LICENSE.txt
 * Zero-dependency XML DOM parser for Cactus configuration files (rabbit-cactus).
 */

#ifndef ST_CACTUS_PARAMS_PARSER_H_
#define ST_CACTUS_PARAMS_PARSER_H_

#include <stdbool.h>
#include <stdint.h>

typedef struct _rcXmlAttr {
    char *name;
    char *value;
    struct _rcXmlAttr *next;
} RcXmlAttr;

typedef struct _rcXmlNode {
    char *name;
    RcXmlAttr *attrs;
    struct _rcXmlNode *children;
    struct _rcXmlNode *next;
} RcXmlNode;

/*
 * Cactus parameters object.
 */
typedef struct _cactusParams {
    RcXmlNode *root; // The root node
    RcXmlNode *cur;  // Current search root node
} CactusParams;

/*
 * Cleanup the CactusParams.
 */
void cactusParams_destruct(CactusParams *p);

/*
 * Load the CactusParams.
 */
CactusParams *cactusParams_load(char *file_name);

/*
 * Set the root node of the params tree.
 */
void cactusParams_set_root(CactusParams *p, int num, ...);

/*
 * Whether the parameter is present: the node path exists and the attribute is set on it.
 */
bool cactusParams_has(CactusParams *p, int, ...);

/*
 * Get a string parameter.
 */
char *cactusParams_get_string(CactusParams *p, int, ...);

/*
 * Get an integer parameter.
 */
int64_t cactusParams_get_int(CactusParams *p, int, ...);

/*
 * Get a float parameter.
 */
double cactusParams_get_float(CactusParams *p, int, ...);

/*
 * Get a sequence of integers.
 */
int64_t *cactusParams_get_ints(CactusParams *p, int64_t *length, int, ...);

#endif /* ST_CACTUS_PARAMS_PARSER_H_ */
