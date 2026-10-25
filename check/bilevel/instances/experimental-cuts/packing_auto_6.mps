* Exact optimum3/4; extra resource rows are redundant scaled copies.
NAME          packing_auto_6
ROWS
 N  OBJ
 L  LEAD
 L  RES0
 L  RES1
 L  RES2
 L  RES3
 L  RES4
 L  RES5
 L  G0
 L  G1
COLUMNS
    x0        LEAD      1
    x0        G0        1
    x1        LEAD      1
    x1        G1        1
    y0        OBJ       1
    y0        RES0      2
    y0        RES1      4
    y0        RES2      4
    y0        RES3      8
    y0        RES4      6
    y0        RES5      12
    y0        G0        1
    y1        OBJ       1
    y1        RES0      2
    y1        RES1      2
    y1        RES2      4
    y1        RES3      4
    y1        RES4      6
    y1        RES5      6
    y1        G1        1
RHS
    rhs       LEAD      1
    rhs       RES0      2
    rhs       RES1      3
    rhs       RES2      4
    rhs       RES3      6
    rhs       RES4      6
    rhs       G0        1
    rhs       G1        1
    rhs       RES5      9
BOUNDS
 BV bnd       x0
 BV bnd       x1
 LO bnd       y0        0
 LO bnd       y1        0
ENDATA
