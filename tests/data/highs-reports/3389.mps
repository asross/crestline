NAME          DUALFIX_TIE
OBJSENSE
  MAX
ROWS
 N  obj
 G  g_lo
 L  g_up
 G  pin_lo
 L  pin_up
COLUMNS
    MARKER    'MARKER'                 'INTORG'
    x         obj       0.01
    x         g_lo      -1000000
    x         g_up      -1000000
    y         g_lo      1499999
    y         g_up      1499999
    y         pin_lo    1
    y         pin_up    1
    MARKER    'MARKER'                 'INTEND'
RHS
    RHS       g_lo      -500000
    RHS       g_up      499999
    RHS       pin_lo    1
    RHS       pin_up    1
BOUNDS
 UP BND       x         3
 UP BND       y         3
ENDATA
