# Paper II manuscript: change log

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
