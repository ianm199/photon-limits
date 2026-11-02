Correctness audit: mode-converter forward model at h = 1/60 .. 1/240 for fixed physical designs
(audit/g1_refine_pod.py on a c8a.8xlarge, slot audit, $0.71). out.jsonl holds one line per h.
The f = 5 (h = 1/300) attempt failed with MemoryError in scipy.linalg.solve (34k scatterers); err.txt.
Waveguide rows per h: 15, 31, 45, 61 (the inclusive slab test adds a row at even multiples).
