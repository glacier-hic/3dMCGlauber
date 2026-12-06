# Electric charge without energy density in the initial state

## Question and scope

With `useQuarks=1`, electric charge is put on string ends or remnants
independently of where the energy is, as baryon number was before
[2026-12-05-baryon-rest-mass.md](2026-12-05-baryon-rest-mass.md). Net electric
charge in a cell with too little energy cannot be carried by any hadron state.
The lightest charged hadron is the pion, so a cell needs an invariant mass
density M of at least m_pi |nQ| (m_pi = 0.1396 GeV). The questions were how often
electric charge lands in cells that fail this test, why, and whether the capped
rest-mass fix used for baryons (`baryon_rest_mass`) also works for electric
charge.

In scope: the electric charge columns of the string rows (`Qe_l`, `Qe_r`,
`eta_s_Qe_l`, `eta_s_Qe_r`, columns 25-28), the energy profiles of `MakeDensity`,
and a Python prototype on string files. MUSIC (`../MUSIC` at `8e7bfa0`, which
already has the baryon fix as `string_baryon_rest_mass`) was read but not changed.

## Setup and reproduction

- 3dMCGlauber `50405a1`, clean tree. macOS 26 (Darwin 25.6), Apple silicon,
  Homebrew GCC 15, default CMake flags (asserts on).
- Runs use the [input](../input) defaults (`useQuarks=1`,
  `ISBaryonInStringJunction=1`, `FSBaryonFluctStringBreaking=0`, `lambdaQ=1`,
  `lambdaQs=0`, `FSelectricChargeInStringProb=0.2`, Woods-Saxon, 0-100%), seed
  11, with `FSElectricQFluctStringBreaking` 0 (default) and 1. Au+Au at 200 and
  7.7 GeV (100 events each) and p+p at 200 GeV (1000 events), string output,
  from a scratch directory with a copy of `tables/`:

  ```sh
  EXE=$REPO/build/src/3dMCGlb.e REPO=$PWD WORK=/scratch \
      doc/2026-12-06-electric-charge-rest-mass/run.sh AuAu200_Q1 100 Au Au 200 \
      batch_density_output=0 FSElectricQFluctStringBreaking=1
  ```

- Scripts are in [2026-12-06-electric-charge-rest-mass/](2026-12-06-electric-charge-rest-mass/).
  `qfix.py` reuses the deposition of
  [../2026-12-05-baryon-rest-mass/strings.py](2026-12-05-baryon-rest-mass/strings.py)
  (MakeDensity eta profiles, sigma_eta = 0.5, sigma_x = 0.4 fm, grid
  0.2 fm x 0.2 fm x 0.1, sources integrated over time). It adds a net-charge
  grid and reports the share of |Q| in cells with M < mQ |nQ|.
  `compare.py` compares two batch-output runs.

  ```sh
  python3 qfix.py 0.1396 0.938 $WORK/runs/AuAu200_Q1 30   # 400 events for p+p
  python3 compare.py $WORK/runs/b_AuAu200_Q1_B $WORK/runs/b_AuAu200_Q1_BQ
  ```

### Where electric charge sits

With the default `ISBaryonInStringJunction=1`, valence quarks carry electric
charge (2/3 or -1/3) and no baryon number. The baryon number sits on a soft parton.
The baryon rest mass therefore does nothing for most charges. With
`FSElectricQFluctStringBreaking=0` a charge follows its quark to the string end
(eta_s_Qe = eta_s of the end); with 1 the whole nucleon charge goes into one
string with probability 0.2, at a rapidity sampled along the string
([Glauber.cpp](../src/Glauber.cpp#L1001), `lambdaQ=1`), and otherwise to the
remnant. Charges on string rows are 75% (Au+Au 200 GeV) and 48% (p+p) of |Q| with
flag 0, and 26% and 15% with flag 1. Checked on 20 events each: every charge lies
within the eta_s range of its string, and every remnant-row charge is at the
remnant end.

The string row has no rapidity column for the charge. QCDString computes
eta_s_Qe from y_Q with a linear map between the string ends
([QCDString.cpp](../src/QCDString.cpp#L182)). Inverting it with the row's
(eta_s_left, y_l) and (eta_s_right, y_r) gives y_Q exactly, and gives the end's y
for charges at an end (flag 0 and remnants). No new column is needed.

## Results

### Size of the problem and causes

Share of |Q| in cells with M < m_pi |nQ| (all; string rows, remnant rows). The
variants add up from left to right: `bfix` is the baryon fix as now in MakeDensity
and MUSIC (capped, mN = 0.938 GeV, baryon on its string); `qon` also moves the
charges onto the string (x_perp at their eta_s; no energy moved); `qfix` is `qon`
plus the capped electric-charge rest mass with mQ = m_pi.

| System | FS Q flag | base | bfix | qon | qfix |
| --- | --- | --- | --- | --- | --- |
| Au+Au 200 GeV | 0 | 0.0000 (0.0001, 0.0000) | 0.0000 (0.0001, 0.0000) | 0.0000 (0.0000, 0.0000) | 0.0000 (0.0000, 0.0000) |
| Au+Au 200 GeV | 1 | 0.0016 (0.0053, 0.0004) | 0.0017 (0.0057, 0.0004) | 0.0003 (0.0000, 0.0004) | 0.0003 (0.0000, 0.0004) |
| Au+Au 7.7 GeV | 0 | 0.0000 (0.0000, 0.0000) | 0.0009 (0.0012, 0.0000) | 0.0000 (0.0000, 0.0000) | 0.0000 (0.0000, 0.0000) |
| Au+Au 7.7 GeV | 1 | 0.0001 (0.0003, 0.0000) | 0.0007 (0.0035, 0.0000) | 0.0000 (0.0000, 0.0000) | 0.0000 (0.0000, 0.0000) |
| p+p 200 GeV | 0 | 0.0006 (0.0000, 0.0011) | 0.0014 (0.0019, 0.0011) | 0.0006 (0.0000, 0.0011) | 0.0007 (0.0000, 0.0013) |
| p+p 200 GeV | 1 | 0.031 (0.168, 0.007) | 0.033 (0.179, 0.007) | 0.0057 (0.0000, 0.0068) | 0.0050 (0.0000, 0.0058) |

30 Au+Au and 400 p+p events. Baryon-number deficit shares for the same events,
for comparison: 0.014-0.027 (Au+Au) and 0.19-0.20 (p+p) at base, 0.003-0.006
and 0.056-0.064 after `bfix`. The electric-charge fix leaves them unchanged to
within 0.0007.

- Against m_pi the problem is small, except for p+p with
  `FSElectricQFluctStringBreaking=1`. There 17% of the charge on string rows is
  in deficit cells. A whole nucleon charge (|Q| = 1) is put at a sampled
  eta_s in a thin string.
- **The cause is the transverse offset found for baryons.** A charge is deposited
  at its end (`x_l`, `x_r`: nucleon position plus quark offset) while the string's
  energy at that eta_s is at `x_perp`. Moving the charge onto its string (`qon`)
  removes the whole deficit of string-row charges in every system, without moving
  energy.
- The baryon fix alone slightly increases the charge deficit (e.g. 0.0000 to 0.0009
  at 7.7 GeV, flag 0). The baryon's rest mass is taken first from the remnant
  at its end, which is also where the charges of that end are.
- What is left after `qfix` is on remnant rows whose mass is below m_pi |Q|, so
  the row cannot pay. With flag 1, 28% (Au+Au 200 GeV), 30% (7.7 GeV), and 16%
  (p+p) of all charges have a row that cannot pay in full after the baryons; with
  flag 0, 3%, 11%, and 5%. Overlap with other sources hides most of
  this in Au+Au (at most 0.04% of |Q| left in deficit cells); in p+p it is 0.07%
  (flag 0) and 0.5% (flag 1).

### Choice of mQ

The rest mass per unit charge is a parameter. m_pi is the physical minimum for a
single charge and moves little energy. With mQ = mN = 0.938 GeV (as if every
charge were a proton, on top of the baryon rest mass), `qfix` changes dE/deta at
|eta_s| < 0.5 by -9.3 +- 1.8% (Au+Au 200 GeV, flag 0) and -9.6 +- 0.4% (p+p,
flag 0), against `bfix`. It still leaves 0.1-10% of |Q| in deficit cells (by
the stricter mN |nQ| test), almost all on remnant rows. This would need refitting
the model parameters and is not recommended. The rest mass of a proton's baryon
number is already there through `baryon_rest_mass`.

## Implementation in MakeDensity

The capped fix is in [MakeDensity.cpp](../src/MakeDensity.cpp), behind the new
parameter `electric_charge_rest_mass` (GeV per unit |Q|; default 0, off;
documented in [input](../input)). It is the baryon fix extended to the two
charge columns:

- `split_string_energy` first serves the baryons (unchanged). Then each electric
  charge Q takes up to |Q| `electric_charge_rest_mass` cosh(y_Q) from what is left
  of its own row: the remnant at its end, then the string centre, then the other
  remnant. Nothing is taken from other rows, so each row keeps its energy.
- y_Q comes from `electric_charge_rapidity`, the inverse of QCDString's linear
  map (clamped to [y_l, y_r]; a row with eta_s_left = eta_s_right uses the end's y).
- The source is a Gaussian at `eta_s_Qe` with the shared eta_s normalization,
  at `string_transverse_position` (on the string, like the baryon source). The 1D,
  2D, 3D profiles and the eccentricities all use it. The three deposition loops
  now iterate over the four point sources (two baryons, two charges); with
  `electric_charge_rest_mass=0` they do the same operations as before.
- The parameter is excluded from the minimum-bias table header, because it does
  not change string counts.

Only energy profiles change. String files, `nB` and `nQ` profiles, the
random-number stream, and the events are unchanged. The charge density itself is
not moved: MakeDensity outputs it only in 1D, and string files carry no charge
transverse position.

### Validation

Same build, seed 11, batch output with 2D, 3D, and eccentricities
(`batch_eccentricity_output=1 batch_2Ddensity_output=1`), Au+Au 200 and 7.7 GeV
(30 events) and p+p 200 GeV (400 events), each with
`FSElectricQFluctStringBreaking` 0 and 1:

- With the parameter absent, all 13 output files are bit-identical to `50405a1`,
  both with `baryon_rest_mass` absent and with `baryon_rest_mass=0.938` (12 run
  pairs).
- With `baryon_rest_mass=0.938 electric_charge_rest_mass=0.1396` against
  `baryon_rest_mass=0.938`: `nB`, `nQ`, `events_summary.dat`,
  `rapidity_shift.dat`, and the TATB eccentricities are bit-identical. Only the
  energy profiles and energy eccentricities change:

  | System | FS Q flag | dE/deta(\|eta_s\| < 0.5) change | Prototype (`qfix` vs `bfix`) | Largest bin change | Mean \|d eps_2\| (\|eps_2\|) |
  | --- | --- | --- | --- | --- | --- |
  | Au+Au 200 GeV | 0 | -0.15 +- 0.03% | -0.15% | 0.3% | 0.0004 (0.34) |
  | Au+Au 200 GeV | 1 | +0.11 +- 0.03% | +0.11% | 0.1% | 0.0010 (0.33) |
  | Au+Au 7.7 GeV | 0 | +0.18 +- 0.04% | +0.18% | 0.3% | 0.0009 (0.45) |
  | Au+Au 7.7 GeV | 1 | +0.12 +- 0.02% | +0.12% | 0.4% | 0.0009 (0.36) |
  | p+p 200 GeV | 0 | -0.04 +- 0.01% | -0.04% | 1.9% | 0.0000 (0.13) |
  | p+p 200 GeV | 1 | +0.24 +- 0.07% | +0.24% | 2.1% | 0.0002 (0.14) |

  Paired errors over events; bin changes are of the mean in unit eta_s bins with
  |eta_s| < 5 and more than 1 GeV; eps_2 at |eta_s| < 0.5. The prototype numbers
  are from the string-output runs, which have the same events (identical
  `events_summary.dat` lines, checked for three settings).
- Energy is conserved. On the output grid (|eta_s| <= 7.2) the event energy
  changes by at most 3e-7 in Au+Au, and by more than 1e-3 in 1 (flag 0) and 2
  (flag 1) of 400 p+p events, by energy crossing the grid edge. A driver that
  deposits the string files (400 p+p, 100 Au+Au per setting) on an eta_s grid of
  -20 to 20 finds the total energy equal to the rows' energy to 2.5e-7 (single
  precision output), with and without the charge rest mass.
- Four new tests in [MakeDensity_UnitTest.cpp](../src/MakeDensity_UnitTest.cpp):
  a charge inside the string takes |Q| mQ cosh(y_Q) from the centre, with y_Q from
  eta_s_Qe (exact profile; a negative charge; the baryon rest mass alone leaves
  the charge alone); a charge at an end uses the end's y; charges are served after
  baryons (a light string goes entirely to the baryon), and capped by the row; and
  the source is on the string in 2D and 3D (energy moments with
  `stringTransverseShiftFrac` 0 and 1). Returning the end's y for every charge
  fails the first and last tests. Putting the source at the end's transverse
  position fails the last one. All 11 test executables pass. They were built from
  a copy with doctest's x86 `int $3` replaced by `__builtin_trap()` (see the baryon
  report); the repository's `doctest.h` is unchanged.

## Recommendation

1. Use `electric_charge_rest_mass=0.1396` together with `baryon_rest_mass`. The
   fix needs no new column and no change of the string files or the random-number
   stream. It changes mid-rapidity dE/deta by at most 0.25%.
2. **MUSIC needs the same change** to deposit what these profiles show. MUSIC deposits
   the charge at `x_pl`/`x_pr` (`get_hydro_rhoQ_source` in
   `hydro_source_strings.cpp`), which is cause 1 above. It should place charges on the
   string at their eta_s, as it now does for baryons with
   `string_baryon_rest_mass`, and add the capped charge sources after the baryon
   sources. Without the move, most of the deficit in p+p with flag 1 stays in
   hydro, whatever MakeDensity shows. The move alone (`qon`) is the larger part of
   the fix.

   Update: done in MUSIC `6cfa020` (branch `string-charge-rest-mass`) as
   `string_charge_rest_mass`, with the same rule and order; see its
   `doc/string_charge_rest_mass.md`.
3. Light remnants carrying charge remain (at most 0.04% of |Q| in deficit cells in
   Au+Au, 0.5% in p+p with flag 1). As for baryons, fixing them needs a physics
   change when the remnant is formed.

## Validation and limitations

- The prototype conserves each row's energy exactly (checked per event). Unlike the
  baryon prototype it does no Pz refit, because the capped fix moves little energy.
  The deficit test uses time-integrated sources, the centre at `x_perp`, and
  depends somewhat on the widths and grid.
- The test M >= m_pi |nQ| is a necessary condition for the net charge alone. It
  ignores the joint constraint with baryon number and strangeness from the EoS.
- With `ISBaryonInStringJunction=0` a quark carries both B = 1/3 and its charge at
  the same point. The baryon and charge rest masses then add (mN/3 + 2/3 m_pi for a
  u quark) instead of sharing. With m_pi this overcounts by at most 0.09 GeV per
  quark. That setting was not run.
- One seed, 30 Au+Au and 400 p+p events per setting, default parameters otherwise.
  `lambdaQ < 1`, `lambdaQs > 0`, other systems, and centrality selection were not
  run. No hydro was run.
