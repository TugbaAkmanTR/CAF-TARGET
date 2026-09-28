using StructuralIdentifiability

ode = @ODEmodel(
    x1'(t) = x1(t)*(1-(0.001*x1(t)))*(k1_hat*(x3(t)/(alpha1 + x3(t)))),
    x2'(t) = beta - 0.0042*x2(t) - db*u1(t)*x2(t) + 0.0417*x3(t),
    x3'(t) = -0.0125*x3(t) + db*u1(t)*x2(t) - 0.0417*x3(t),
    x5'(t) = x5(t)*(1-(0.001*x5(t)))*(k1_hat*(x7(t)/(alpha1 + x7(t)))),
    x6'(t) = beta - 0.0042*x6(t) - db*u2(t)*x6(t) + 0.0417*x7(t),
    x7'(t) = -0.0125*x7(t) + db*u2(t)*x6(t) - 0.0417*x7(t),
    x9'(t) = x9(t)*(1-(0.001*x9(t)))*(k1_hat*(x11(t)/(alpha1 + x11(t)))),
    x10'(t) = beta - 0.0042*x10(t) - db*u3(t)*x10(t) + 0.0417*x11(t),
    x11'(t) = -0.0125*x11(t) + db*u3(t)*x10(t) - 0.0417*x11(t),
    y1(t) = x1(t),
    y2(t) = x2(t),
    y3(t) = x5(t),
    y4(t) = x8(t),
)
                       


println(assess_identifiability(ode,known_ic=[x1,x4,x7]))
#println(assess_identifiability(ode,known_ic=[x1,x2,x3,x4,x5,x6,x7,x8,x9]))