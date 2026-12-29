dedx-erpa  
A package for ion beam stopping power calculations for plasma targets.
	[![DOI](https://zenodo.org/badge/551664720.svg)](https://doi.org/10.5281/zenodo.23519877)

Contents:  
1. dief.py, for computing RPA dielectric functions, and stopping powers of  
   ions in a uniform electron gas. Used to tabulate the stopping numbers on  
   a grid of temperature and density grid.  
2. dedx.f, a fortran program to convolve the eRPA stopping powers and the  
   electron density distribution to generate stopping powers of any atomic  
   species.  
3. dedx.py, a driver to compute the electron density distribution in the  
   average atom model, and invoke dedx.f to generate the stopping powers.  
4. t##.dat, a set of tables for proton in uniform electron gas stopping powers  
   calculated with dief.py. used by dedx.py and dedx.f to compute stopping  
   powers for arbitrary electron density distributions.  
5. nuclear.py, nuclear_gk.py, the *nuclear / ion* stopping power (elastic  
   ion-ion at low T -> projectile-ion/target-ion Fokker-Planck drag at finite T;  
   Faussurier 2013). Combined with the eRPA electronic stopping above, this gives  
   a total stopping power from cold solids through warm/hot dense matter to fusion  
   plasmas. See the "Nuclear stopping power" section below and nuclear_model_notes.md.  
6. various utility and example scripts, plus validation drivers:  
   nuc_test.py, nuc_fac_compare.py, nuc_gap_fig.py (electronic+nuclear vs PSTAR),  
   nuc_ion_verify.py (ion stopping vs Fokker-Planck), alpha_dt_verify.py (alpha-DT).  
7. data/, proton in cold targets for Z=1-92 and select compounds. data  
   for each material is in the sub-directory named after its chemical symbol.  
   dedx.dat contains the dedx and range. dedx.pdf is a plot of the dedx vs E,  
   and range.pdf is a plot of range vs E. data/refs/ holds independent  
   reference data used for validation.  

Python dependencies: numpy, scipy>=1.14, matplotlib (see requirements.txt), plus  
pfac (the FAC Python interface, installed from source -- see below).  

Instructions for running dedx.py:  

1. Download and install FAC from https://github.com/flexible-atomic-code,  
   which is needed for computing electron density distributions with  
   average atom models. Use FAC commit b81f7d1 (November 2023). It runs elements  
   and compounds, and reproduces the electron densities in data/ most closely.  
   With conda, on Linux or macOS:  

```
conda create -n dedx -c conda-forge python=3.11 numpy scipy matplotlib "setuptools<75" pip make c-compiler=1.11 fortran-compiler=1.11 gnuconfig
conda activate dedx
git clone https://github.com/flexible-atomic-code/fac.git
cd fac
git checkout b81f7d1
cp "$CONDA_PREFIX"/share/gnuconfig/config.* .
./configure --prefix="$CONDA_PREFIX"
make lib
make pfac
make install-pfac
```

   dedx.py also runs with the FAC master branch from commit 6e15687 (27 December  
   2026), but that version is much slower on cold targets that contain hydrogen,  
   such as water (minutes instead of seconds). Master versions between  
   19 March and 26 December 2026 do not work.  
   With any version, keep the default average atom settings: the dedx parameters  
   were fitted to densities computed with them.  

2. Modify Makefile and compile dedx.f using make  

3. python dedx.py --zp= --zt= ... some necessary options described below:  
--zp= projectile z, default 1  
--zt= target z  
--zc= for compound targets, a comma separated z for individual components.  
--wc= for compund targets, a comma separated weights of components by number.  
--fc= if zc & wc are not given, fc is the chemical formula of the compound.
      e.g., Al2O3 for aluminum oxide.  
--d=  target density in g/cc  
--t=  target temperature in eV  
--taa= min temperature used for running average atom model. default 0.25 eV.  
       run aa model with very low temperatures can cause convergence problems.  
       electron density distribution of 0.5 eV aa model is practically the same  
       as the room temperature case of 0.025 eV.  
--od= output directory  
--emin= minimum projectile energy in MeV, default 1e-3  
--emax= maximum projectile energy in MeV, default 100.0  
--mep= number of projectile energy points, default 100
--mout= if 1, also ouput radii-dependent contribution to dedx 
--frho= the file path for the density distribution function to be used in  
        dedx.f. normally, the density is to be computed with average atom  
	model. so no frho needs to be given. but if a density file already  
	exists, it can be used by specifying --aa=0  
--aa= run average atom mode.  
       2, generate electron density distribution by running aa model.  
       1, aa has been run before, just prepare the density distribution using  
          the data from the previous aa run.  
       0, the density distribution file is already present in the output dir.  
--mloss= the mode for computing the stopping power.  
       0, use the fitting formula from the RPA model of Wang et al.  
          PoP, vol. 5, no. 8, pp. 2977, 1998  
       1, use RPA stopping powers without corrections.  
       2, with local field correction (LCF)  
       3, without LFC, but with strong binary collision correction  
       4, with LFC and strong binary collision corrections.  
       11/12/13/14, same as 1/2/3/4, with the addition of Barkas term.  
       21/22/23/24, same as 1/2/3/4, with the addition of the Barkas and
       Bloch terms.  The Bloch (Z^4) term is the leading nonperturbative
       projectile-charge correction; it is regularized by a velocity cutoff
       so that it vanishes at the cold-matter stopping peaks (leaving the cold
       fits unchanged) and for ions slower than the plasma electrons (thermal
       or Fermi velocity), is active at the higher velocities of hot plasmas,
       and is capped so the stopping cannot go negative.  
       By default, the bound electron correction term is included.  
       if mloss has a third digit of 1, the bound electron correction
       is omitted  
       The most sensible mode for common calculations would be mloss=24, which  
       is the default if mloss is not specified.  
--v=  verbose level. if 0, the script runs silently. otherwise, progress is printed.

Examples:  
1. Proton in aluminum, solid density at room temperature.  
python dedx.py --zt=13 --aa=2 --d=2.7 --t=0.025 --od=ColdAl  

2. Proton in Mylar (C5H4O2), rho=1.35, te=10.0. average atom model for  
   compounds may take a while to compute.  
python dedx.py --zc='1,6,8' --wc='4,5,2' --aa=2 --d=1.35 --t=10.0 --od=MylarWDM  

3. This is equivalent to example 1.  
python dedx.py --fc=Al --aa=2 --d=2.7 --t=0.025 --od=ColdAl  

4. Alpha (3.5 MeV He-4) in a DT hot spot, using the Z=1 hydrogen surrogate at the  
   DT electron density (40.3 g/cc H = DT 100 g/cc), Te=Ti=10 keV, with the  
   ion-sphere ionic potential and the real D,T ion masses:  
python dedx.py --zp=2 --zt=1 --d=40.3 --t=10000 --ti=10000 --aa=2 --nuc=1 \  
    --npot=ionsphere --imass=2.014,3.016 --iwt=1,1 --od=AlphaDT_plasma  
   Multiply the range column by 2.515/1.008 for the real DT areal density  
   (rho_R ~ 0.51 g/cm2, consistent with BPS and the Zylstra MD fit). See examples/.  

4. This is equivalent to example 2.  
python dedx.py --fc=H4C5O2 --aa=2 --d=1.35 --t=10.0 --od=MylarWDM  

After running dedx.py, the output directory contains dedx.dat file.   
the headers starts with '#', and list:  
 nzt = number of constituent atoms  
  zt = target atom z array,  
  wt = target atom weight array,  
  zp = projectile z,  
  rs = unit cell radius,  
  te = electron temperature,  
 rho = material density,  
zbar = mean charge of plasma,  
 mep = number of energy points  
 
the data section has 3 columns,  
      Energy/AMU (MeV)  
      dEdx(10^-15 eV/cm2/atom)  
      Range(mg/cm2)  

Nuclear stopping power (cold matter -> WDM)  

dedx.f / dedx.py compute the *electronic* stopping power. The companion module
nuclear.py adds the *nuclear* (elastic ion-ion) stopping power using the
classical two-body model of Faussurier, Blancard & Gauthier, Phys. Plasmas 20,
012705 (2013). The two contributions are returned in the same units
(10^-15 eV cm^2/atom) and add to give the total stopping power, consistent from
cold solids through warm/hot dense matter. See nuclear_model_notes.md for the
equations and validation.  

Enable it by adding options to dedx.py:  
--nuc=  1 to also compute nuclear stopping (default 0).  
--npot= comma-separated pair potentials, subset of gk,ionsphere,yukawa  
        (default gk). CHOOSE BY REGIME:  
        * gk (Gordon-Kim) -- for COLD and WARM DENSE MATTER (targets with bound  
          electrons). Builds the projectile-target interaction from the average-  
          atom bound+free electron density with the full electron-gas energy  
          (electrostatic + Thomas-Fermi kinetic + Dirac exchange + PW92  
          correlation, Faussurier/Stein volume scaling); reproduces the cold NIST  
          nuclear stopping. Do NOT use for a fully-ionized plasma: its bound-  
          electron overlap adds a fixed large-impact-parameter feature that breaks  
          the Rutherford 1/v^2 high-velocity limit and over-predicts the ionic  
          stopping (the code emits a RuntimeWarning if you do this).  
        * ionsphere -- for a FULLY-IONIZED PLASMA (bare ions screened by free  
          electrons). Recovers the correct 1/v^2 high-velocity limit; use this  
          for hot-plasma alpha/ion stopping.  
        * yukawa -- Debye screening; over-screens at solid density (Debye length  
          >> ion-sphere radius), so prefer ionsphere for dense plasmas.  
        The 'total'/range column is ionization-aware: it uses ionsphere for a  
        (nearly) fully-ionized target and gk otherwise.  
--imass= ionic-channel target isotope mass(es) in amu, comma-separated, with  
--iwt=   matching number weights (e.g. --imass=2.014,3.016 --iwt=1,1 for  
        equimolar D,T). The elastic ion-ion term goes as 1/m_target, so a Z=1  
        electron-density-matched surrogate (proton mass 1.008) over-weights a DT  
        ion channel by ~2.2x. --imass overrides the ionic-channel mass ONLY; the  
        electronic AA, ne, and range normalization stay on the surrogate.  
        (Default: the Z-keyed atomic mass.)  
--ti=   ion temperature in eV (default = Te). The finite-Ti Maxwellian average  
        (Eq. 6) captures the thermal motion of the target ions. Below a threshold  
        E* the projectile is slower than the thermal ions and the net ion-ion  
        energy exchange becomes a GAIN (the projectile is heated by the bath, i.e.  
        it has thermalized) -- a stopping power is an energy-loss rate, so the  
        table is floored at 0 there (total = electronic). That signed energy-  
        exchange is real physics but a different quantity; it is available from  
        nuclear.eps_n_Maxwell and is used by alpha_dt_verify for the  
        thermalization point. Set --ti=0 for the Ti=0 form (Eq. 10, always >= 0).  
--gkmuffin= GK target density beyond the Wigner-Seitz cell: 1 = muffin-tin  
        interstitial free-electron sea (consistent with the eRPA electronic  
        treatment; default), 0 = isolated neutral atom. The two differ by <0.5%  
        in cold matter and up to ~5% in hot dense matter (see notes).  
--plot= 1 to also save dedx_nuc.pdf: a log-log plot of the electronic,  
        nuclear/ionic (one curve per requested potential), and total stopping  
        power, plus the total range, with the run conditions in the title. The  
        x-axis defaults to E/AMU >= 1e-3 MeV (~1 keV/AMU); plot_nuclear(od,  
        emin=, emax=) overrides the limits (emin=None shows the full grid).  

This writes dedx_nuc.dat in the output directory, with columns  
      Energy/AMU (MeV)  
      dEdx_e   (electronic, 10^-15 eV cm^2/atom)  
      dEdx_n[<pot>]  (one column per requested potential)  
      dEdx_tot (electronic + chosen potential)  
      range (mg/cm2)       -- CSDA pathlength of the total stopping  
      proj_range (mg/cm2)  -- projected (practical) range = range * detour  
      detour               -- projected/CSDA ratio  
and, with --plot=1, the figure dedx_nuc.pdf.  The same plot can be made from an  
existing run with  python -c "import nuclear; nuclear.plot_nuclear('<od>')".  

The projected (practical) range is the quantity that Ziegler/SRIM, Janni, PSTAR,  
and the IAEA tables quote alongside the CSDA pathlength.  It is obtained from the  
nuclear momentum-transfer (transport) cross section sigma_tr = 4*pi*S, where S is  
the same impact-parameter integral the model evaluates for nuclear stopping: the  
projectile's mean direction cosine decays as exp(-int N sigma_tr ds), so  
proj_range = int <cos theta> ds.  This reproduces the PSTAR projected/CSDA ratio  
for protons above ~0.1 MeV; near end of range the transport closure overestimates  
the projected range (the last microns are large-angle single scattering) and the  
value is potential-model dependent.  

The combined (electronic + nuclear) model spans cold solids through warm/hot  
dense matter and on to fusion plasmas: at low T the nuclear term is the classical  
elastic ion-ion ("nuclear") stopping; at finite T it becomes the projectile-ion /  
target-ion drag of the Fokker-Planck slowing-down (the same physics as the ion  
term in Mehlhorn, J. Appl. Phys. 52, 6522, 1981).  

Examples:  
1. Proton in cold aluminum, nuclear stopping with all three potentials + plot:  
python dedx.py --zt=13 --d=2.7 --t=0.025 --aa=2 --nuc=1 --npot=gk,ionsphere,yukawa --plot=1 --od=ColdAl  

2. Proton in warm water, Gordon-Kim nuclear stopping only:  
python dedx.py --fc=H2O --d=1.0 --t=10.0 --aa=2 --nuc=1 --npot=gk --od=WarmH2O  

Validation / example drivers:  
python nuc_test.py fig1        # cold Al, three potentials vs NIST/ZBL nuclear  
python nuc_test.py sweep       # Te=1/10/100/1000 eV, nuclear growth + range cut  
python nuc_fac_compare.py      # FAC implementation vs the paper (SCAALP), proton-Al  
python nuc_gap_fig.py          # total = best-kappa electronic + GK nuclear vs PSTAR  
python nuc_ion_verify.py       # finite-Ti ion stopping vs the Fokker-Planck drag  
python alpha_dt_verify.py      # 3.5 MeV alpha in DT: e/ion crossover ~30 keV, range  

Note: the analytic Yukawa potential overestimates the nuclear stopping at high  
projectile energy (its long screened-attractive tail); nuclear stopping there  
is negligible vs electronic, and gk is the recommended potential.  

## References and citation

If you use **dedx-erpa/dedx**, please cite the paper and the software release:

- **Paper:** T. A. Mehlhorn, M. F. Gu, and I. Golovkin, "An Enhanced RPA-LDA Model
  for Ion Stopping Power from Cold Matter to High-Energy Density Plasmas: A Unified,
  Open-Source Framework," *Phys. Plasmas* **33**, XXXXXX (2026).
  https://doi.org/10.1063/5.0350289
- **Software (v1.0.0):** T. A. Mehlhorn, M. F. Gu, and I. Golovkin,
  *dedx-erpa/dedx: e-RPA/LDA ion stopping-power code*, Zenodo (2026).
  https://doi.org/10.5281/zenodo.23519878
  (all versions: https://doi.org/10.5281/zenodo.23519877)

A machine-readable `CITATION.cff` is included, so GitHub's "Cite this repository"
button and most reference managers can generate these automatically.

Please also cite the underlying methods. The electronic stopping is the eRPA model
of P. Wang, T. A. Mehlhorn, and J. J. MacFarlane, *Phys. Plasmas* **5**, 2977 (1998).
The cold-insulator band-gap correction and the nuclear/ion stopping (Faussurier,
Blancard & Gauthier, *Phys. Plasmas* **20**, 012705, 2013) are described in
`nuclear_model_notes.md` and the manuscript drafts under `docs/`.

License  

dedx-erpa is free software released under the GNU General Public License,  
version 3 (GPLv3). You may run, study, share, and modify it under the terms of  
that license; derivative works must also be licensed under the GPL. The full  
license text is in the LICENSE file.  

dedx-erpa builds on the Flexible Atomic Code (FAC) by M. F. Gu, which is itself  
released under GPLv3, and adopts the same license for consistency and  
compatibility.  

Copyright (C) 2026 T. A. Mehlhorn, M. F. Gu, and I. Golovkin.  

This program is free software: you can redistribute it and/or modify it under  
the terms of the GNU General Public License as published by the Free Software  
Foundation, either version 3 of the License, or (at your option) any later  
version. This program is distributed in the hope that it will be useful, but  
WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or  
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more  
details. You should have received a copy of the GNU General Public License  
along with this program. If not, see <https://www.gnu.org/licenses/>.    
