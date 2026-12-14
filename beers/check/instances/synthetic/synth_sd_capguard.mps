NAME synth_sd_capguard
ROWS
 N obj
 L Phi
 L Lambda
 L V2
 L V4
 L V5
 L A0
 L A1
 L A2
 L A3
 L A4
 L A5
COLUMNS
    a_1 obj 1
    a_1 A0 -1
    a_1 A1 1
    a_2 obj 1
    a_2 V2 1
    a_2 A0 1
    a_2 A1 -1
    a_2 A2 -1
    a_2 A3 1
    a_3 obj 1
    a_3 A2 1
    a_3 A3 -1
    a_3 A4 -1
    a_3 A5 1
    a_4 obj 1
    a_4 V4 1
    a_5 obj 1
    a_5 V5 1
    a_5 A4 1
    a_5 A5 -1
    x_1 Lambda 1
    x_1 A0 -1
    x_2 Lambda 1
    x_2 A1 -1
    x_3 Lambda 1
    x_3 A2 -1
    x_4 Lambda 1
    x_4 A3 -1
    x_5 Lambda 1
    x_5 A4 -1
    x_6 Lambda 1
    x_6 A5 -1
    MARK0000 'MARKER' 'INTORG'
    y_2 Phi 1
    y_2 V2 1
    y_4 Phi 1
    y_4 V4 1
    y_5 Phi 1
    y_5 V5 1
    MARK0001 'MARKER' 'INTEND'
RHS
    rhs Phi 3
    rhs Lambda 1
    rhs V2 1
    rhs V4 1
    rhs V5 1
BOUNDS
 UP bnd a_1 1
 UP bnd a_2 1
 UP bnd a_3 1
 UP bnd a_4 1
 UP bnd a_5 1
 UP bnd x_1 1
 UP bnd x_2 1
 UP bnd x_3 1
 UP bnd x_4 1
 UP bnd x_5 1
 UP bnd x_6 1
 UP bnd y_2 1
 UP bnd y_4 1
 UP bnd y_5 1
ENDATA
