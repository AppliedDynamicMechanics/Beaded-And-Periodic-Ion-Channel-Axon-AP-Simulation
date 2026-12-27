TITLE Second Leak Channel (independent of HH model)

NEURON {
    SUFFIX leak2
    NONSPECIFIC_CURRENT ikl
    RANGE gkl, ekl
}

UNITS {
    (mA) = (milliamp)
    (mV) = (millivolt)
    (S) = (siemens)
}

PARAMETER {
    gkl = 0.0005 (S/cm2)  : second leak conductance
    ekl = -85 (mV)        : reversal potential for second leak
}

ASSIGNED {
    v (mV)
    ikl (mA/cm2)
}

BREAKPOINT {
    ikl = gkl * (v - ekl)
}
