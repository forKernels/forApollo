#ifndef FAPO_ROUTE_H
#define FAPO_ROUTE_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Dense directed row-major costs. n in [1,64], diagonal zero, positive
   edges, nonnegative entry costs, -1 disables an edge or starting node.
   Maximum cost per item (INT32_MAX-1)/n. Output includes both endpoints.
   Lowest index wins ties. Returns 0, -1 invalid or -2 unreachable. */
int fapo_route_v1(int n, const int32_t *costs, int cells, const int32_t *starts,
                  int goal, int32_t *path, int capacity, int *length, int32_t *total);
#ifdef __cplusplus
}
#endif
#endif
