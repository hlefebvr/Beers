* OPT=3/4; best diagonal-policy closure=1/2.
NAME          radial_policy_tworesources
ROWS
 N  OBJ
 L  LEAD
 L  RES0
 L  RES1
 L  G0
 L  G1
COLUMNS
    x0        LEAD      1             G0        1
    x1        LEAD      1             G1        1
    y0        OBJ       1             RES0      2
    y0        RES1      4             G0        1
    y1        OBJ       1             RES0      2
    y1        RES1      2             G1        1
RHS
    rhs       LEAD      1             RES0      2
    rhs       RES1      3             G0        1
    rhs       G1        1
BOUNDS
 BV bnd       x0
 BV bnd       x1
 LO bnd       y0        0
 LO bnd       y1        0
ENDATA
