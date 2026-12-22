"""Find the sign convention of the non-holomorphic part of omega for which the S-law holds."""
from mock_theta import *
tau = mpc("0.13", "0.9")
for s2 in (1, -1):
    for s4 in (1, -1):
        def wt(t, s2=s2, s4=s4):
            return 2 * e(2 * t / 3) * omega(e(t)) + 2 * s2 * V(6, 2, 2 * t) + 2 * s4 * V(6, 4, 2 * t)
        def g(t):
            return matrix([ft(t), wt(t / 2), wt((t + 1) / 2) / z3])
        dT = g(tau + 1) - MT * g(tau)
        dS = g(-1 / tau) - sqrt(-1j * tau) * (MS * g(tau))
        print("V2 sign %+d, V4 sign %+d:  T defect %s   S defect %s" % (s2, s4, nstr(max(abs(x) for x in dT), 3), nstr(max(abs(x) for x in dS), 3)))
