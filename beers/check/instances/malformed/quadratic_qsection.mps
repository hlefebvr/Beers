NAME          SYNTHDR
ROWS
 N  OBJROW
 L  RF1
 L  RF2
COLUMNS
    X         OBJROW         1.0
    X         RF1            1.0
    Y         OBJROW         1.0
    Y         RF1           -1.0
    Y         RF2            1.0
RHS
    RHS       RF1            0.0
    RHS       RF2          100.0
BOUNDS
 UP BND       X              2.0
 UP BND       Y              3.0
QSECTION      OBJROW
    X         X              2.0
ENDATA
