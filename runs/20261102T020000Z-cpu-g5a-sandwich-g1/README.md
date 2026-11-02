# G5a task 1: sandwich of the 0.9659 design against every certified G1 result

Design: the original Julia L-BFGS design (`runs/20261101T234000Z-cpu-g1-original-julia-physicalbounds-scs/julia_lbfgs_theta_purity.txt`),
purity 0.9659063933698557 (Julia; `builder/modeconv_scale_design.py eval` gives 0.965906393369851).
Command, per certificate: `certifier/bin/certify sandwich --result <certificate.json> --fom 0.9659063933698557` (tolerance 0).
Certifier source sha256 1e3cb43e7cf8756372696fd099d6310d8961800f0cc773dea5d029a1cb866c7e.

Every certified result is consistent (exit 0): 36 certificates on 4 instance files, bound minus design from 0.01274
(CSDP on g1-modeconv-60x96) upward. `certificate_naive.json` files are the un-rescaled cuLoRADS duals; they certify
valid but useless bounds (83,849 and 978.69) and are listed for completeness. The -pbjl rows pass too, but -pbjl is
not a relaxation of the physics, so its sandwich is not evidence for it.
