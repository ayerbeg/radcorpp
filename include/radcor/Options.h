// radcor — C++ translation of K. Slifer's nradcor.f (2005), itself derived from
// L. Whitney's radcor.f. Physics: Stein et al. PRD 12, 1884 (1975) Eq. A82,
// iterative unfolding of Mo & Tsai RMP 41, 205 (1969) Eq. IV.2.
//
// Every switch and parameter of a run. The defaults are the recommended physics settings: all
// known defects of the original Fortran fixed and no experiment-specific corrections.
// setFortranDefaults() reproduces the original program exactly (its defects included), for
// comparisons with it; each defect can also be switched individually. The labels B-n refer to
// the chapter "Known defects" of the manual; U:/P: are line numbers of the original Fortran.
#pragma once
#include <string>
#include <vector>

namespace radcor {

// Every setting of a run. Filled with defaults, then modified by setOption() ("--set key=value").
struct Options {
  // --- physics switches (U:151-158) -------------------------------------------
  bool internal = true;          // internal RC (t_r, vertex/vacuum F-bar)
  bool external = true;          // external RC (t_b, t_a, xi)
  bool collisional_loss = false; // most-probable collisional-loss shift (needs deltas/deltap)
  bool finite_acc = false;       // E94-010 finite-acceptance factor (QFS tables, acc_cells)
  bool radiate = false;          // "radiate a Born xs" mode (needs nitt=1, one spectrum)

  // --- numerical parameters (U:163-167) ----------------------------------------
  double delta = 10.0;           // Delta [MeV], soft/hard photon split          (CUTE)
  int simpson_min = 80;          // Simpson minimum number of intervals          (NUM)
  double simpson_step = 1.0;     // Simpson maximum step [MeV]                   (DEL)
  int nitt_override = -1;        // >0 overrides NITT from the input file

  // --- target mass per nucleon (U: 931.494, P: 938.272) ------------------------
  double amass = 931.494;

  // --- collisional losses [MeV] by spectrum index (if not given per spectrum) ---
  std::vector<double> deltas;    // before the vertex
  std::vector<double> deltap;    // after the vertex

  // --- defects of the original Fortran (true = reproduce it) --------------------
  bool del_overwrite = false;    // B-2: DEL=CUTE after the first point (U:494)
  bool spence_legacy = false;    // B-1: Li2(sin^2 th/2) via 50-term series (U:383-389);
                                 //      false = Stein A44 Phi(cos^2 th/2) (exact Li2)
  double b_stein = 4.0 / 3.0;    // b used in the Stein kernels (U:495 "4./3. ! A45")
  bool ejsz_cap = false;         // Whitney's FEP upper limit cap E_s/eta_s - 3 MeV (W:476-478),
                                 // commented out in the shipped U code
  bool spline_bug = false;       // B-3: NR spline with Y2(I-2) instead of Y2(I-1) (U:1491)
  double spline_y2zero = 0.0;    // value read at the out-of-bounds Y2(0) (gfortran build: 0.0)
  bool tbta_lag = false;         // B-9: Tb/Ta (COMMON) are set after the integrals of a point
                                 //      (U:497-503), so FES/FEP see the previous point's values
  bool radiate_overwrite = false; // B-4: in RADIATE mode the top spectrum model is overwritten
  bool stat_legacy = false;      // B-10: statistical error of the Born result as in the Fortran:
                                 //      U scales the input error by XSf/XSi (U:592), P copies it (P:567);
                                 //      false = input error / soft factor C (the unfolding is
                                 //      Born = (meas - tails)/C, so d(Born) = d(meas)/C)
  bool es_interp_legacy = false; // B-11: Born model between two beam energies (E_s' tail) interpolated
                                 //      linearly in E_s at fixed nu/E_s, as Whitney (U:969-1022);
                                 //      false = at fixed nucleon invariant mass W, which keeps the
                                 //      quasi-elastic and resonance peaks at their physical positions
                                 //      (manual, "Beam-energy interpolation"). Key: es_interp=nufrac|w
  bool terp_offset = false;      // B-12: TERP (U:886-887, P:888-889) divides the linear interpolation on the
                                 //      first two intervals of a spectrum by (dx + 1e-5), which lowers the
                                 //      model there by dx/(dx+1e-5); false = plain linear interpolation
  bool fill_nonpositive = false; // B-13: unpolarized input, an interior point with xs <= 0 and non-zero neighbours is
                                 //      replaced by the neighbours' mean, its stat error by their sum (U:346-361);
                                 //      false = the run stops and lists such points (nonPositivePoints, Input.h)
  bool acc_extrapolate = false;  // B-6: finite_acc=1 reads the acceptance factor outside the nu range of its table
                                 //      by cubic extrapolation (INTERP mode 15); false = the run stops instead

  // --- finite-acceptance tables input/<cell>_qfs_finite_acceptance.out, by spectrum index ---
  std::vector<std::string> acc_cells;
};

// Settings of the original Fortran programs (unpolarized U or polarized P): its defects (B-1,
// B-2, B-3, B-4, B-6, B-9, B-10, B-11, B-12, B-13) and, for U, the E94-010 collisional losses and acceptance tables. With
// --precision float the output is then byte-identical to the Fortran. Used by "radcor --fortran".
void setFortranDefaults(Options& opts, bool polarized);

// Parse one "key=value" and set the corresponding field of opts. Fortran-style aliases are
// accepted: cute=delta, num=simpson_min, del=simpson_step. Throws std::runtime_error on an
// unknown key or a malformed value.
void setOption(Options& opts, const std::string& keyval);

// All settings as "key=value" text (two lines), for the log and the output headers.
std::string describeOptions(const Options& opts);

}  // namespace radcor
