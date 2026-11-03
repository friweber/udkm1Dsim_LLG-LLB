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

## Polar MOKE and comparison with the data

```bash
python plot_moke.py tbfe2_results.npz walz_data.txt tbfe2
```

`simulate.py` also calculates the polar MOKE of every delay with `ud.PolarMOKE`:
the two circular eigenmodes `N± = sqrt(eps_xx (1 ∓ Q m_z(z)))` are propagated through
the strained stack by characteristic matrices (Višňovský), giving the complex Kerr
angle `θ_K + i ε_K = i (r+ − r−)/(r+ + r−)` with n = 2.75, k = 2.90 and
Q = 0.006 − 0.011i at 400 nm. `plot_moke.py` compares the background-subtracted,
normalized echo at 230 ps with the data extracted from Walz et al. (Table 1) and
the quasi-static strain (Table 3); the data file is not part of the repository.
