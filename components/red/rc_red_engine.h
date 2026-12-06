#ifndef RC_RED_ENGINE_H_
#define RC_RED_ENGINE_H_

#include <map>
#include <string>
#include "../../include/rc_core/rc_red_api.h"

namespace rc_red {

/* Execute full CLI-compatible Red workflow with deterministic OpenMP parallelism. */
int run_red_cli_params(std::map<std::string, std::string> *param, int requested_threads);

} // namespace rc_red

#endif /* RC_RED_ENGINE_H_ */
