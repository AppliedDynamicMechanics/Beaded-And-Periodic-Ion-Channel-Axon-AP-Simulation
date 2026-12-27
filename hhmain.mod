TITLE Modified Hodgkin-Huxley model with n^4 for K current

UNITS {
    (mA) = (milliamp)
    (mV) = (millivolt)
    (S) = (siemens)
    (uF) = (microfarad)
}

NEURON {
    SUFFIX hhmain
    USEION na READ ena WRITE ina
    USEION k READ ek WRITE ik
    NONSPECIFIC_CURRENT il
    RANGE gnabar, gkbar, gl, el, ena, ek
    GLOBAL minf, hinf, ninf, mtau, htau, ntau
}

PARAMETER {
    gnabar = 0.3 (S/cm2)
    gkbar = 0.03 (S/cm2)
    gl = 0.0003 (S/cm2)
    ena = 55 (mV)
    ek = -85 (mV)
    el = -65 (mV)
}

STATE {
    m h n
}

ASSIGNED {
    v (mV)
    celsius (degC)
    gna (S/cm2)
    gk (S/cm2)
    ina (mA/cm2)
    ik (mA/cm2)
    il (mA/cm2)
    minf hinf ninf
    mtau (ms) htau (ms) ntau (ms)
}

BREAKPOINT {
    SOLVE states METHOD cnexp
    gna = gnabar * m^3 * h
    ina = gna * (v - ena)
    gk = gkbar * n^4
    ik = gk * (v - ek)  
    il = gl * (v - el)
    
}

INITIAL {
    rates(v)
    m = minf
    h = hinf
    n = ninf
}

DERIVATIVE states {
    rates(v)
    m' = (minf - m) / mtau
    h' = (hinf - h) / htau
    n' = (ninf - n) / ntau
}

PROCEDURE rates(v(mV)) {
    : Computes rate and other constants at the current v
    LOCAL alpha, beta, sum, q10

UNITSOFF

    q10 = 3^((celsius - 6.3)/10)

    :m gate
    alpha = 0.1 * vtrap(-(v + 40), 10)
    beta = 4 * exp(-(v + 65)/18)
    sum = alpha + beta
    mtau = 1 / (sum * q10)
    minf = alpha / sum

    :h gate
    alpha = 0.07 * exp(-(v + 65)/20)
    beta = 1 / (1 + exp(-(v + 35)/10))
    sum = alpha + beta
    htau = 1 / (sum * q10)
    hinf = alpha / sum

    :n gate
    alpha = 0.01 * vtrap(-(v + 55), 10)
    beta = 0.125 * exp(-(v + 65)/80)
    sum = alpha + beta
    ntau = 1 / (sum * q10)
    ninf = alpha / sum

UNITSON
}

FUNCTION vtrap(x,y) {
    : Trapezoidal function to avoid division by zero
    if (fabs(x/y) < 1e-6) {
    vtrap = y * (1 - x / y / 2)
    } else {
    vtrap = x / (exp(x/y) - 1)
    }
}
