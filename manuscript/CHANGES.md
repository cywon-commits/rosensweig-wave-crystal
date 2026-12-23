# Paper II manuscript: change log

## 2026-12-23 (second entry): figure decisions, vector figures, Appendixes B and C (W3b)

Author's decisions: the four two-column figures stay as they are (1B); Fig. 3 is set across two columns (2B).
All five figures are now included as vector PDF at their natural size (5.8 to 6.6 in wide, type as drawn, 7 to 9 pt),
written by make_paper_figures.py and make_fig5.py with TrueType (Type 42) fonts; no Type 3 fonts. Content of the
figures unchanged. Appendix B (six-wave reduction: Schur complement, bonds, C3 sectors, action of the mirror times
time reversal, meaning of the entries of Table II) and Appendix C (residuals, grid, sampling of the projected
bands, harmonics and derivative in the radiative width, supercells) are written. Table II caption corrected: the
phases are those of the stiffness matrix, and the contributions are the splittings with one kind of bond phase kept.
No calculation changed.

## 2026-12-23: stage W3 draft

Key sentence K1 with the second sentence as revised on 2026-12-23 (radiative width below a tenth of the gap for a
step wall, exponentially smaller for a smooth one; lifetime set by viscosity unless the wall is sharper than the
pattern wavelength). Journal: Physical Review E, Regular Article, companion to Paper I.

Written: Sec. II Model and symmetries (Table I), III Dirac mass at leading order (three-wave ring, gaps, valley
Chern numbers), IV Setting the triad phase with a template, V Methods, VI Nonlinear crystal (mass 2.4 times the
leading-order law, winding rule, Table II), VII Walls (one mode per valley, bound segment, radiative width,
Table III), VIII Viscous lifetime, Appendix A (radiative width). Placeholders: abstract, I Introduction,
IX Discussion, X Conclusion (stage W4); Appendix B (six-wave reduction, only the statement) and Appendix C
(numerical details) are marked W3b.

Compiled with REVTeX 4.2 (distribution of 2023-05-30 supplied by the author): 9 pages, no errors, no undefined
references, no overfull boxes. No calculation changed in this version.

Open points:
- Figures are the PNG drafts of scripts make_paper_figures.py and make_fig5.py. For W5 they must be redrawn as
  vector PDF at the final width; four of the five are set across two columns (the writing guide allows one or two),
  and Fig. 3 at one column has text below 7 pt. Changing the layout of figures is for the author to approve.
- Fig. 4 names the walls A and B of the first-order problem; Fig. 5 names the walls of the nonlinear crystal by the
  change of Theta along +G_1. The text does not identify them with each other: the chirality of the first-order
  problem has not been compared with that of the nonlinear doublet.
- Sec. VII A says that template walls are 1.5 to 4.5/k_c wide (amplitude equations at k_c R = 0.01) and therefore
  lie between the step and the smooth wall of Sec. VII C. Their width at finite amplitude has not been computed.
- refs.bib: TODO-hoyle2000 (title missing) and TODO-jackiw1976 (entered from memory) are not verified; paperI is
  the companion manuscript. References for valley modes in fabricated wave crystals and for templates are added in W4.
- The AI statement in Sec. V is a draft wording.
- Numbers quoted in the text and their sources: outline.md (claims table), tables.md, README sections of scripts 9-20.

## 2026-12-23 (W4): abstract, Introduction, Discussion, Conclusion

Wording (no change of any computed result):
- Abstract written from the confirmed key sentence; Introduction (4 paragraphs + organization), Discussion
  (mass as a phase; what to measure; setting Theta; losses; limits), Conclusion.
- Data statement in Appendix C now names the repository; the version tag is still open.
- Title kept.

New statement that is not in W1-W3 (one line of algebra, no numerics):
- Discussion, "What to measure": for a first-harmonic pattern the two hollows differ in depth by
  6 sqrt(3) R sin(Theta/3), hence Delta_up = (t/3R) x depth difference at leading order.
  From zeta0 = sum 2R cos(G_j.x + Theta/3) at G_j.x = +-2 pi/3.

References: 13 new entries, each checked against its Crossref record (title, authors, volume, pages, year;
none retracted). TODO- prefixes removed from hoyle2000 and jackiw1976 after the check. Read in full earlier:
cowley1967, gailitis1977, friedrich2011, shani2010, domino2016, kharbedia2024. Cited from title/abstract only,
to be read by the author before submission: semenoff1984, xiao2007, martin2008, jackiw1976, lu2017, ma2016,
laforge2019, makwana2020, golubitsky1984, hoyle2000, beetz2008.

Open for the author: acknowledgments and funding; AI statement wording; version tag; source of the fluid
constants (rho = 1324 kg/m^3, sigma = 0.059 N/m) to be cited; tilted-field coefficient not computed.

## 2026-12-23 (check after W4): see CHECKS.md

No calculation changed. Corrections:
- Introduction: the symmetry statement now covers crystals in which a mirror, not inversion, protects the Dirac point
  (found on reading lu2017 and laforge2019); makwana2020 is a square structure and is cited as such.
- "39 values" of Theta -> 38 (count in data/valley_chern_3wave.csv).
- Fluid constants now cited (boyer2009, read in full: rho, sigma, chi_i = 0.69, viscosity close to water).
- Discussion: modulation of 5 % and viscosities of 4.7 and 120 mPa s from beetz2008 added.
- Table order fixed (I, II, III); Fig. 4, Fig. 5, and Table III moved nearer to their mentions; three unused bib entries removed.

## 2026-12-23 (three references read from the author's PDFs)

Wording only: Sec. II B now states what golubitsky1984 contains (sum of phases separates hexagons at 0 and pi from
triangles, regular triangles at pi/2); the two sentences that cite semenoff1984 say "energies of the two sublattices".
jackiw1976 agrees with Eq. (17) as cited. hoyle2000 is the only reference still cited from its record alone.
