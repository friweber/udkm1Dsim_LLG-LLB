# One-way vs. two-way magnetoelastic coupling in TbFe2(110)

```bash
python simulate.py tbfe2_results.npz
python plot.py tbfe2_results.npz tbfe2
```

`simulate.py` heats a TbFe2(110) 450 nm / Nb 50 nm / Al2O3 stack (1 mJ/cm² absorbed,
18 nm penetration depth, 1.3 T out of plane) and solves the LLG of every 2 nm layer
together with the linear chain using `ud.MagnetoElastic`, once with
`back_action=False` (strain -> m, as in Walz et al., APL 127, 052406 (2025)) and once
with the two-way coupling, for a Gilbert damping of 0.1 and 2.0.

Simplifications: an effective in-plane easy axis plus thin-film shape anisotropy
instead of the cubic K1, K2 of TbFe2; constant magnetization norm; no interlayer
exchange; magnetoelastic energy `b2/(2 sqrt 2) eta_zz (m_z^2 - m_x^2)`, which gives
the field of Eq. (3) of Walz et al. with b2 = -140 MJ/m³.
