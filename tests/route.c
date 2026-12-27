#include "route.h"
#include <assert.h>
int main(void) {
    int a[] = {0,2,20,-1,0,4,-1,-1,0}, starts[] = {3,10,-1}, p[3], n, cost;
    assert(!fapo_route_v1(3,a,9,starts,2,p,3,&n,&cost));
    assert(n == 3 && p[0] == 0 && p[1] == 1 && p[2] == 2 && cost == 9);
    starts[0] = -1;
    assert(fapo_route_v1(3,a,9,starts,0,p,3,&n,&cost) == -2);
    assert(!fapo_route_v1(3,a,9,starts,1,p,3,&n,&cost) && n == 1 && cost == 10);
    assert(!fapo_route_v1(1,a,1,starts+1,0,p,1,&n,&cost) && cost == 10);
    assert(fapo_route_v1(3,a,8,starts,2,p,3,&n,&cost) == -1);
    assert(fapo_route_v1(3,a,9,starts,2,p,2,&n,&cost) == -1);
    a[1] = INT32_MAX;
    assert(fapo_route_v1(3,a,9,starts,2,p,3,&n,&cost) == -1);
}
