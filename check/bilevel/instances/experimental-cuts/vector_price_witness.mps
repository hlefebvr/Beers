* Continuous leader simplex x0+x1<=3/4; optimum is5/8.
* Concavity reduces the minimum to(0,0),(3/4,0),(0,3/4).
NAME          vector_price_witness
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
    y0        RES1      1             G0        1
    y1        OBJ       1             RES0      1
    y1        RES1      2             G1        1
RHS
    rhs       LEAD      0.75          RES0      1
    rhs       RES1      1             G0        1
    rhs       G1        1
BOUNDS
 UP bnd       x0        1
 UP bnd       x1        1
 LO bnd       y0        0
 LO bnd       y1        0
ENDATA
