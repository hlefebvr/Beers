* Exact LP-LP and MIP-LP optimum1: spend budget1 on x1, removing profit3
* item y0; then y1=1. Every available sum is >=1 and every profit is >=1,
* so follower value is >=1. Reversed gates and nonprefix resource row.
NAME          packing_density_one_resource
ROWS
 N  OBJ
 L  LEAD
 L  G0
 L  RES0
 L  G1
COLUMNS
    x0        LEAD      1
    x0        G1        1
    x1        LEAD      1
    x1        G0        1
    y0        OBJ       3
    y0        G0        1
    y0        RES0      1
    y1        OBJ       1
    y1        RES0      1
    y1        G1        1
RHS
    rhs       LEAD      1
    rhs       G0        1
    rhs       RES0      1.5
    rhs       G1        1
BOUNDS
 BV bnd       x0
 BV bnd       x1
 LO bnd       y0        0
 LO bnd       y1        0
ENDATA
