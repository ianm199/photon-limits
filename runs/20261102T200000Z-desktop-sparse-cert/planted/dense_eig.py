import json, sys, numpy as np
spec = json.load(open(sys.argv[1])); G = np.fromfile(sys.argv[2], dtype=np.complex128)
N = spec["n_px"]; G = G.reshape(N, N)
E = np.array(spec["incident_field"]["re"]) + 1j*np.array(spec["incident_field"]["im"])
g = np.array(spec["source_coupling"]["re"]) + 1j*np.array(spec["source_coupling"]["im"])
chi = complex(spec["chi"]["re"], spec["chi"]["im"]); rho = spec["rho_vac"]
w_re, w_im, kap = spec["normalization"]["w_re"], spec["normalization"]["w_im"], spec["normalization"]["kappa"]
def F(y):
    m = 2*N+1; ym = y[m-1]
    a = y[0:2*N:2] - ym*w_re; b = y[1:2*N:2] - ym*w_im; gam = a - 1j*b
    K = np.zeros((N+1, N+1), complex)
    K[:N, :N] = np.eye(N)/chi - G; K[:N, N] = -E
    M = gam[:, None]*K[:N, :]
    A = np.zeros((N+1, N+1), complex); A[:N, :] = M
    H = (A + A.conj().T)/2
    H[N, N] += ym*kap
    phi = -1/(4*rho)
    H[N, :N] += -phi*g; H[:N, N] += np.conj(-phi*g)
    return H
for f in sys.argv[3:]:
    y = np.loadtxt(f)
    ev = np.linalg.eigvalsh(F(y))
    print(f, "lambda_min %.6e  next %.6e  lambda_max %.3e" % (ev[0], ev[1], ev[-1]))
