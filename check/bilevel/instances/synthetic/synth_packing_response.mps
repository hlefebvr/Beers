NAME          RESPONSE
ROWS
 N  OBJROW
 L  BUDGET
 L  RESOURCE
 L  CAP1
 L  CAP2
COLUMNS
    X1        BUDGET         1.0
    X1        CAP1           1.0
    X2        BUDGET         1.0
    X2        CAP2           1.0
    Y1        OBJROW         1.0
    Y1        RESOURCE       1.0
    Y1        CAP1           1.0
    Y2        OBJROW         2.0
    Y2        RESOURCE       1.0
    Y2        CAP2           1.0
RHS
    RHS       BUDGET         1.0
    RHS       RESOURCE       0.5
    RHS       CAP1           1.0
    RHS       CAP2           1.0
BOUNDS
 UP BND       X1             1.0
 UP BND       X2             1.0
 UP BND       Y1             1.0
 UP BND       Y2             1.0
ENDATA
