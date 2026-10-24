* True LP optimum19/20; uniform radial bound19/29.
NAME          optimized_radial_strict
ROWS
 N  OBJ
 L  LEAD
 L  RES0
 L  RES1
 L  G0
 L  G1
COLUMNS
    x0        LEAD      10            G0        1
    x1        LEAD      10            G1        1
    y0        OBJ       1             RES0      20
    y0        RES1      40             G0        1
    y1        OBJ       1             RES0      40
    y1        RES1      20             G1        1
RHS
    rhs       LEAD      1             RES0      20
    rhs       RES1      39             G0        1
    rhs       G1        1
BOUNDS
 BV bnd       x0
 BV bnd       x1
 LO bnd       y0        0
 LO bnd       y1        0
ENDATA
