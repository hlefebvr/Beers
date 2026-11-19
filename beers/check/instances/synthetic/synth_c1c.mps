NAME          SYNTHC1C
ROWS
 N  OBJROW
 L  RF1
 L  RC
COLUMNS
    X         OBJROW        -1.0
    X         RF1           -1.0
    X         RC             1.0
    Y         OBJROW         1.0
    Y         RF1            5.0
    S         OBJROW         2.0
    S         RF1           -1.0
    Z         OBJROW         1.0
    Z         RC             1.0
RHS
    RHS       RF1            2.0
    RHS       RC             6.0
BOUNDS
 UP BND       X              1.0
 LO BND       Y              1.0
 UP BND       Y             10.0
 UP BND       Z              5.0
ENDATA
