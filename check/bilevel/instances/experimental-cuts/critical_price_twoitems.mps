NAME          critical_price_twoitems
ROWS
 N  OBJ
 L  LEAD
 L  RES
 L  G0
 L  G1
COLUMNS
    x0        LEAD      1             G0        1
    x1        LEAD      1             G1        1
    y0        OBJ       2             RES       1
    y0        G0        1
    y1        OBJ       1             RES       1
    y1        G1        1
RHS
    rhs       LEAD      1             RES       1
    rhs       G0        1             G1        1
BOUNDS
 BV bnd       x0
 BV bnd       x1
 LO bnd       y0        0
 LO bnd       y1        0
ENDATA
