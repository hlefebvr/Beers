NAME          multibudget_price_overlap
ROWS
 N  OBJ
 L  LEAD0
 L  LEAD1
 L  RES
 L  G0
 L  G1
 L  G2
COLUMNS
    x0        LEAD0     1             G0        1
    x1        LEAD0     1             LEAD1     1
    x1        G1        1
    x2        LEAD1     1             G2        1
    y0        OBJ       1             RES       1
    y0        G0        1
    y1        OBJ       3             RES       1
    y1        G1        1
    y2        OBJ       1             RES       1
    y2        G2        1
RHS
    rhs       LEAD0     1             LEAD1     1
    rhs       RES       3             G0        1
    rhs       G1        1             G2        1
BOUNDS
 BV bnd       x0
 BV bnd       x1
 BV bnd       x2
 LO bnd       y0        0
 LO bnd       y1        0
 LO bnd       y2        0
ENDATA
