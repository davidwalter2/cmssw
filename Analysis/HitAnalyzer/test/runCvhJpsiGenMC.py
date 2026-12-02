## CVH gen-closure refit driver for the inclusive B->J/psi+X MC ALCARECO
## (2016 postVFP, produced with CMSSW_10_6_20_patch1, split=1, gen kept).
## Adapted from runCvhJpsi.py (data driver) for the pixel edge / single-
## column hit study: fits J/psi->mumu candidates with fitFromGenParms=True
## (reference state frozen to gen kinematics -> no mass constraint, no
## weak modes; validated unbiased in the past), so hit-pathology biases
## can be measured directly against gen truth.
##
## Default input collections are the ALCARECOTkAlJpsiX labels of the MC
## (tracks + JpsiOnlyResonances candidates); the Golden-JSON and HLT
## filters of the data driver are dropped / made opt-in.
import FWCore.ParameterSet.Config as cms
import FWCore.ParameterSet.VarParsing as VarParsing
import os

from Configuration.Eras.Era_Run2_2016_cff import Run2_2016
from Configuration.AlCa.GlobalTag import GlobalTag

opts = VarParsing.VarParsing('analysis')
opts.register('tightG4eStepper', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'tighten the Geant4e field-integration tolerances in the FIT to '
              'match the simulation (see the block after geantRefit_cff). '
              'False reproduces every result before 2026-08-08.')
opts.register('input', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'comma-separated absolute paths or root:// URLs of ALCARECO files')
opts.register('inputFileList', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'text file with one input path per line (the MC has ~10 events '
              'per file, so runs typically need many files); combined with '
              'input= if both are given')
opts.register('fitFromGenParms', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'freeze the 10 vertex/kinematic reference parameters to the '
              'gen-muon values (gen-closure mode, default True)')
opts.register('applyHltFilter', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'require one of the J/psi HLT paths (default False for MC '
              'closure; the ALCARECO selection already ran)')
opts.register('useLegacyPairLoop', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'ignore the JpsiOnlyResonances candidates and pair all tracks '
              'in the module (legacy fallback; default False)')
opts.register('fillHitDiagnostics', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'store per-pixel-hit diagnostic branches (hitdiag_*): local '
              'residuals + side-resolved pathology class')
opts.register('deweightPathoHits', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'deweight pathological pixel hits (x1e-6) instead of using '
              'them: keeps surface+state so hitdiag residuals are unbiased '
              'w.r.t. the rest of the fit; combine with keepPixelEdgeHits='
              'True pixelMinSizeX=1 and fitFromGenParms=True')
opts.register('pixelHitClassCorrections', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'register the per-pixel-module pathology-class correction '
              'parameters (parmtypes 16-21: edge-x-mean/diff, edge-y-mean/'
              'diff, sizeX1, sizeY1) and emit their Jacobian columns; use '
              'with keepPixelEdgeHits=True pixelMinSizeX=1')
opts.register('corFile', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'optional correction file (parmtree/x, one entry per catalog '
              'parameter) applied via corparms_, e.g. the fitted class '
              'corrections from write_classcorr_corfile.py')
opts.register('pixelLorentzParam', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'physics mode: replace edge-x-mean/sizeX1 by a per-module '
              'delta-tan(thetaL) parameter (parmtype 22) with a Jacobian '
              'column on EVERY valid pixel hit (weights: size-1 = 1, '
              'x-edge = lorentzWedge, regular = lorentzWclean)')
opts.register('lorentzWclean', 0.67, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'dtanLA response weight of regular (clean) pixel hits '
              '(measured: digitizer twin-sample study)')
opts.register('lorentzWsize1', 0.02, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'dtanLA response weight of size-1 pixel hits (measured ~0: '
              'pixel-center quantisation)')
opts.register('lorentzWedge', 0.45, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'dtanLA response weight of x-edge pixel hits (low-stats '
              'measurement, +-0.4)')
opts.register('injectLorentzTan', 0., VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'closure test: inject a true Lorentz-angle mismatch of this '
              'size (shifts every valid pixel hit local-x by t/2*w*value)')
opts.register('injectLorentzWclean', -999., VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'clean-hit response weight used for the INJECTION (response-'
              'model error study); < -900 = same as lorentzWclean')
opts.register('nEvents', 500, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int, 'number of events to process (-1 = all)')
opts.register('fillJac', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool, 'store per-track Jacobians')
opts.register('fillGrads', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool, 'store per-event gradient + packed Hessian')
opts.register('fillGradsFactored', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'store per-event gradient + low-rank factored Hessian (H = B^T B)')
opts.register('doTrigger', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'read TriggerResults::HLT (off for private samples without HLT)')
opts.register('doVtxConstraint', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'apply the common-vertex constraint in the two-track fit: state '
              'index 6, the signed track-track PCA distance, is frozen at zero '
              'and the fitted mass is the vertex-constrained one. Jpsi_mass_unc '
              'carries the unconstrained mass, so either can be formed offline. '
              'False leaves index 6 free (a plain two-track fit through the PCA)')
opts.register('minLegHits', 8, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'minimum valid hits on the WEAKER leg. Default 8, 0 = off: a '
              'thin leg is BACKGROUND -- by gen truth on DY, 82-93 % of what '
              'this removes is a duplicate or unmatched pairing '
              '(0.885 +- 0.026) at 0.9983 +- 0.0004 signal efficiency -- and '
              'every candidate with a non-finite exported mass resolution in '
              'dy_vtxon has a leg of one or two hits while its PAIR total is '
              '13-23, so a pair-sum cut cannot see them and this can.')
opts.register('minNdof', 1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'minimum degrees of freedom of the two-track fit, required '
              'BEFORE the fit. ndof = nvalid + nvalidpixel - 10 (+3 beamspot, '
              '+1 pointing, +1 vertex constraint), i.e. one coordinate per '
              'strip hit and two per pixel hit against the ten state '
              'parameters the common vertex costs. The default 1 means more '
              'than nine measurement coordinates with the vertex constraint '
              'on and more than ten with it off: at ndof == 0 the fit is '
              'exactly determined (chi2 identically zero, chi2/ndof 0/0) and '
              'the factored-Hessian export aborts the process. 0 disables.')
opts.register('minPairHits', -1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'minimum number of VALID HITS summed over the two legs (pixel '
              'hits counted once). -1 = auto = 10 with the vertex constraint '
              'on, 11 with it off -- the same requirement as minNdof read on '
              'hits rather than on measurement coordinates. 0 disables.')
opts.register('exportVtxResidual', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'export the VERTEX-CONSTRAINT RESIDUAL (the track-track PCA '
              'distance of the two-track fit, state index 6) as a CF '
              'resolution term: Jpsi_vtxres/vtxsig/vtxz, the per-block '
              'influence resinfvtxv and the cfvtx_* exponents')
opts.register('doSimHits', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'read tracker PSimHits (input must retain them)')
opts.register('fitSimHitPositions', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'rung-E closure: fit simulated hit positions (measured '
              'coordinates only, covariances unchanged); needs doSimHits=True')
opts.register('propagationPtotLimit', 0.05, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'G4e propagation momentum floor [GeV]; the cfi default is 0.05')
opts.register('maxMomentumStepFactor', 2.0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'RELATIVE Gauss-Newton step damping: the max factor by which a '
              'track momentum may change in one iteration (default 2 = p may '
              'at most halve or double). Implemented as the effective floor '
              'max(clampMomentumFloor, p_ref/f) and the symmetric cap p_ref*f, '
              'so the bound is ALWAYS strictly inside p_ref -- unlike the bare '
              'absolute floor it can neither pin a genuinely soft track at a '
              'fixed momentum nor scale the step to exactly zero. Set <=1 to '
              'switch it off and leave clampMomentumFloor as the only bound.')
opts.register('stepBacktracking', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'chi2-based (Armijo) retroactive step backtracking. The chi2 '
              'assembled in iteration k is the realized chi2 of the step taken '
              'at k-1; if it fails the sufficient-decrease test the previous '
              'linearization is restored, that step is halved and the iteration '
              'redone. Costs no extra propagation on the accept path.')
opts.register('stepBacktrackFromIter', 2, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'first Gauss-Newton iteration at which the chi2 backtracking test '
              'may fire (default 2). NOT 1: at iteration 0 the GBL '
              'propagation/kink residuals are identically zero by construction, '
              'so the iteration-0 chi2 is a different objective from every later '
              'one and comparing across that boundary would backtrack every '
              'candidate.')
opts.register('maxChi2Backtrack', 4, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'max chi2-backtracking halvings per accepted step (default 4). '
              'NOTE: distinct from the two/N-track maxBacktracks, which is the '
              'failed-propagation-leg retry budget.')
opts.register('armijoC', 1.e-4, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'Armijo sufficient-decrease coefficient c1 (default 1e-4).')
opts.register('armijoSlack', 1.0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'relative chi2 slack in the Armijo test (default 1.0 = the chi2 may '
              'not more than DOUBLE in one iteration). This is a DIVERGENCE TRAP, '
              'not a line-search tolerance: the CVH/GBL iteration does NOT '
              'monotonically decrease r^T Vinv r (it drifts up ~0.3-0.5 per '
              'iteration even at 1/16 step), so a textbook 1e-4..1e-3 makes it '
              'halve the step forever -- 57 % of gun candidates, 15.6 halvings '
              'each, 6x the propagation cost, no change in the result.')
opts.register('clampMomentumFloor', -1.0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'Gauss-Newton momentum floor [GeV] for the refit step clamp. '
              '<0 (default) = derive it from propagationPtotLimit as '
              '1.25*plimit. THE FLOOR MUST STAY ABOVE THE PROPAGATION LIMIT: '
              'the clamp exists only to keep the Gauss-Newton state out of '
              'the propagator refusal region, so it has to bracket that limit '
              'from above with a small margin. It must NOT be set any higher '
              'than that -- a floor above the physical momentum spectrum pins '
              'soft tracks at the floor (momentum-high, chi2/ndof >> 1) and, '
              'where p_ref is already below it, scales the step to zero and '
              'freezes the fit at its seed, which biases the fitted momentum '
              'and the mass scale built from it.')
opts.register('doRes', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'register resolution families and export the per-candidate '
              'mass-CF ingredients (dV blocks, step records, mass-projected '
              'influence weights)')
opts.register('exportStepRecords', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'write the RAW per-step resolution export (ioniurbanv, msmoliv, '
              'radstepv/radstepspecv, reseigv, resinfv, resinfbv). It is 430 kB '
              'per candidate -- 16 TB over the 40M candidates of the full '
              'calibration -- while the exponents it feeds are written '
              'directly by the in-maker cfqop_*/cfmass_* export, so it is off '
              'by default; set True to re-derive the exponents under a '
              'different model')
opts.register('exportMaterialNoise', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'register the parmtype-15 MATERIAL-GROUP process noise as a '
              'resolution family, so the quadratic term differentiates a '
              "group's WIDTH (its MS covariance and ionization variance, both "
              'scaled by exp(k_g)) as well as its mean loss. It CHANGES the '
              'exported gradient and Hessian of the parmtype-15 columns -- not '
              'the track fit -- so it is off by default')
opts.register('exportVarianceGrads', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'add the VARIANCE (log-det) part of the profiled -2lnL to the '
              'exported global gradient and Hessian: '
              '-r^T V^-1 dV V^-1 r + tr(V^-1 dV) and the expected curvature '
              'tr(dV R dV R). Two-track maker only. With it OFF a parameter '
              'that moves the covariance (parmtype 15 through exp(k_g), and '
              '8/9/10/11 entirely) enters the quadratic hit-chi2 term only '
              'through the MEAN')
opts.register('varianceGradFamilies', [], VarParsing.VarParsing.multiplicity.list,
              VarParsing.VarParsing.varType.int,
              'which parmtypes exportVarianceGrads covers; empty = '
              '{8,9,10,11,15}. 15 alone is LAYOUT-PRESERVING: the '
              'material-group globals are already columns of globalidxv, so '
              'only their VALUES change. 8/9/10/11 are per-module and APPEND '
              'columns to globalidxv and to every array indexed by it')
opts.register('exportObjective', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'write objval/objchisq/objlogdetv/objlogdetc, the marginal '
              'objective r^T R r + ln|V| + ln|C| in double precision. '
              'Validation only -- it costs an ncons x ncons LDLT per '
              'candidate -- and exists so the gradient can be '
              'finite-differenced against what it claims to differentiate')
opts.register('varianceFDGlobalIdx', -1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'IN-MAKER finite difference of the variance gradient at FIXED '
              'linearization: >=0 does that one global index, -2 does every '
              'enabled variance column of families 10/11/15. Perturbs '
              'V -> V + s dV_i with r/F/J held fixed and re-does the profile, '
              'so it tests the assembly (traces, projector, sign, ln|C|) to '
              'O(s^2). Prints VARFD lines')
opts.register('varianceFDEps', 1e-3, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'the s of varianceFDGlobalIdx')
opts.register('exportHitResBlocks', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'register the parmtype-8/9 HIT-RESOLUTION dV blocks in the '
              'influence export (reseigidx/resinfvarv/reshitcls + the '
              'cf*_hitcls/cf*_hitv per-class shares); they are what the '
              'per-hit-class resolution parameters are fitted from. Export '
              'only -- it cannot move the fit. Set False to leave them out of '
              'the tree')
opts.register('exportCfNucel', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'add the NUCLEAR-ELASTIC (hadElastic) family to the CF exponents '
              '(cf*_nuc_ang, cf*_nuc_rec_re/_im, cf*_nuc_jnt_re/_im, nuc_N; per material group with '
              'exportCfGroupExponents). Hadron species only: a muon maker '
              'writes nothing extra')
opts.register('cfKnockonJoint', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'the CF model\'s cf_knockon.KNOCKON_JOINT: a knock-on collision\'s '
              'loss and deflection as one event (cf*_kj_re/_im), the scattering '
              'channel\'s electron term stopping at the e- production threshold')
opts.register('cfQopExact', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'the CF model\'s cf_knockon.QOP_EXACT: the exact energy -> q/p map '
              'of the knock-on (cf*_kx_re/_im) and radiative channels')
opts.register('cfQopLog', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'the CF model\'s cf_knockon.QOP_LOG: the exact map\'s q/p variable '
              'on a logarithmic scale (per collision q ln(p/p\')/p)')
opts.register('exportCfGroupExponents', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'additionally split the CF exponents by parmtype-15 MATERIAL '
              'GROUP (cf*_grp, cf*_grp_ms, ...). This is what lets the fit '
              'float the material amount per group instead of four per-family '
              'k knobs. ~27 kB/candidate against 1.4 kB for the flat '
              'exponents, so it is off unless the output feeds the joint '
              'material+field fit')
opts.register('exportCfExponents', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'compute the resolution-CF exponents in the maker and write them '
              'on the 64-point tau grid (cfqop_* single-track, cfmass_* '
              'two-track). Default True')
opts.register('globalTag', '106X_mcRun2_asymptotic_v17',
              VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'conditions. MUST match the sample: the 106X UL16 default is right '
              'for the UL16 ALCARECO, but a 15_0-native simprod sample needs '
              '150X_mcRun2_asymptotic_v1. Getting this wrong is not cosmetic -- '
              'the single-track closure was biased by a 131X GT supplying '
              '2010-2011 pixel templates against a UL16 simulation, one of the '
              'two conditions mismatches found on 2026-08-07.')
opts.register('trackSrc', 'ALCARECOTkAlJpsiX', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'input track collection (ALCARECOTkAlJpsiMuMu for the standard '
              'TkAl ALCARECO of the JPsiToMuMu MC; pair with useLegacyPairLoop=True)')
opts.register('doMassConstraint', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool, 'apply J/psi mass constraint in the two-track fit')
opts.register('bsConstraint', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'constrain the common vertex to the LUMINOUS REGION: three '
              'Gaussian rows with the beam-width covariance, one per PAIR. '
              'DEFAULT OFF for a J/psi: a charmonium sample is NOT prompt -- '
              'the B -> J/psi X fraction has c*tau ~ 460 um, a few hundred '
              'microns of transverse flight against an ~11 um constraint '
              '(20-30 sigma), and the fit would drag the vertex onto the beam '
              'line and mis-measure both momenta. On for the Z and the Upsilon.')
opts.register('useIdealGeometry', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'Default False (btojpsik option (B), aligned geometry from GT). Set True '
              'only for the AN Stage-1 broken baseline (Stage-2 corrections not applied '
              'here). See openspec/finalize-cvh-producer-15-0-19.')
opts.register('useScalarPot3D', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'use the spherical-harmonic scalar-potential field  '
              'in the CVH refit (default; only model supported in this port)')
opts.register('useOpera3D', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'use the full 3D TOSCA volumetric grid (version: operaVersion) as the baseline '
              'field for the propagator + geopro + globalCor; takes precedence '
              'over useScalarPot3D when True.')
opts.register('useDefaultField', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'use the UNLABELLED default CMSSW field, i.e. what MagneticField_cff '
              'already loaded: VolumeBasedMagneticField 160812 with '
              'useParametrizedTrackerField=True -> the OAE_1103l_071212 tracker '
              'parametrization. REQUIRED for a gen-matched RESOLUTION closure on '
              'standard MC: the SIM propagates through OAE, so refitting with the '
              'full 3D grid instead leaks an eta/phi-coherent shift into the pull '
              'width (measured 2026-08-07: dp/p ~ 8e-4 across eta, 0.155% of unit '
              'variance, and phi is where OAE is structurally blind). Also matches '
              'the stated MC practice in CLAUDE.md. Takes precedence over '
              'useOpera3D and useScalarPot3D.')
opts.register('scalarPot3DInitFile', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'coefficient dump file produced by mfs/dump_coeffs_for_cmssw.py. '
              'Always required: the residual-correction maker uses it to register '
              'parmtype-14 modes and seed their initial coefficients. Also reused '
              'as the field producer init file when useScalarPot3D=True.')
opts.register('runFDClosure', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'Numerical-FD closure of the per-mode chain rule '
              '(debug; runs once on the first chain-rule site)')
opts.register('epsilonFDClosure', 1e-4, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'eps for the FD closure (used as eps * dB_perMode for each test mode)')
opts.register('numberOfThreads', 1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'framework numberOfThreads (numberOfStreams follows the same value)')
opts.register('debugPerIterDump', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'per-iteration debug trace (tree vectors + stdout dbgSeed/dbgIter '
              'lines); use together with eventsToProcess on a few events')
opts.register('eventsToProcess', '', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'comma-separated run:event list to select specific events '
              '(e.g. 278769:15462343,278769:16101980); empty = all')
opts.register('skipEvents', 0, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'skip the first N events of the input (PoolSource skipEvents). '
              'Combined with nEvents this splits ONE input file across several '
              'batch tasks -- a 50k-event ALCARECO file is 7-12 h of CVH in a '
              'single job, so production chunks it into quarters '
              '(skipEvents=k*C nEvents=C). NOTE: PoolSource counts the skip '
              'across the WHOLE fileNames list, so chunking is only '
              'well-defined with a single input file per task.')
opts.register('nIters', 10, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'Gauss-Newton iteration cap per constraint phase (default 10 = baseline)')
opts.register('edmConvergence', 1e-5, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.float,
              'EDM convergence threshold on the reference-state block (default 1e-5; '
              '0 disables early stopping, e.g. for per-iteration trajectory studies)')
opts.register('keepPixelEdgeHits', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'keep pixel hits whose cluster touches the sensor boundary '
              '(isOnEdge) in the fit instead of demoting them to inactive; '
              'the pixelMinSizeX CPE-quality cut applies independently '
              '(default True; False = the 10_6 edge-hit veto)')
opts.register('pixelMinSizeX', 1, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.int,
              'minimum pixel cluster size in x for a hit to stay in the fit '
              '(default 1 admits all clusters; 2 = the 10_6 sizeX>1 cut)')
_defaultGroupsFile = os.path.join(os.environ.get('CMSSW_BASE', ''),
                                  'src/Analysis/HitAnalyzer/data/materialGroups50.txt')
opts.register('materialGroupsFile', _defaultGroupsFile, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'global material model grouping-tier rules file '
              '(Analysis/HitAnalyzer/data/materialGroups{50,100}.txt); empty = off')
opts.register('perStepFieldModes', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'apply the scalar-potential correction and attribute the per-mode '
              'derivatives per Geant4 step instead of piecewise-constant per leg '
              '(leg-structure-free field attribution; default True)')
opts.register('injectFieldModes', [], VarParsing.VarParsing.multiplicity.list,
              VarParsing.VarParsing.varType.int,
              'validation: scalar-potential mode indices whose coefficients '
              'are shifted by injectFieldModeValues (finite differences of '
              'the field columns through the full refit)')
opts.register('injectFieldModeValues', [], VarParsing.VarParsing.multiplicity.list,
              VarParsing.VarParsing.varType.float,
              'shifts for injectFieldModes, same order')
opts.register('localUpdate', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'Gauss-Newton linearisation point: False = re-propagate each '
              'track unscattered from the updated reference state; True = '
              'carry the fitted per-layer states forward and propagate along '
              'the fitted (scattered) trajectory')
opts.register('unscatteredExport', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'with localUpdate=True: take the gradient and Hessian of the global '
              'parameters from one unscattered pass at the converged reference '
              '(the localUpdate=False system there) instead of the localUpdate '
              'system, whose Jacobians carry the fitted kinks and bias the global '
              'fit; every other output stays that of the localUpdate fit. Two more '
              'propagation passes per fit; not together with doRes')
opts.register('skipHitlessSurfaces', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'drop hitless module surfaces (dead-module placeholders, '
              'quality-demoted hits) from the fit; propagation goes hit to hit. '
              'Default True; effective only with globalMaterialModel=True '
              '(auto-disabled otherwise)')
opts.register('globalMaterialModel', True, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'replace the per-module material parameters (parmtype 7) with the '
              'parmtype-15 global material groups of materialGroupsFile '
              '(exclusive switch). Default True (tier-50 groups file from the '
              'release); set False for the legacy per-module parameterisation')
opts.register('propagationDirection', 'anyDirection', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'Geant4ePropagator PropagationDirection. "anyDirection" (default) '
              'picks forward/backward per leg from the target-plane geometry, '
              'recovering legs whose target plane is marginally behind the '
              'state (runaway-leg failure mode); "alongMomentum" is the '
              'legacy forward-only behaviour (bit-identical for all fits '
              'that do not fail with it).')
# The CVH physics/estimator switches (CgfQoPMode, IoniExactDelta, ...) as
# command-line options, so the two-track driver pins the estimator explicitly
# instead of inheriting the cfi default.
# NOTE: the two-track maker has no CGF override hooks, so the propagator never
# substitutes the weight here; CgfQoPMode=1 only pays for computing the block.
import TrackPropagation.Geant4e.cvhSwitches as cvhSwitches
cvhSwitches.register(opts)

opts.register('perModuleBfield', False, VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.bool,
              'per-module B-field corrections (10_6 scheme): one Bz offset per '
              'module (parmtype 6) instead of the scalar-potential modes '
              '(parmtype 14, then not registered); forces perStepFieldModes=False '
              'and needs no scalarPot3DInitFile when the baseline field is not '
              'ScalarPot3D. The full module-level configuration is '
              'perModuleBfield=True globalMaterialModel=False useOpera3D=True '
              '(data; useDefaultField=True for MC where available)')
opts.register('operaVersion', '160812', VarParsing.VarParsing.multiplicity.singleton,
              VarParsing.VarParsing.varType.string,
              'OPERA/TOSCA map used by useOpera3D=True: 160812 (release tables) or '
              '170812 (latest model, DD4hep builder + merged tables on '
              'CMSSW_SEARCH_PATH, see Analysis/HitAnalyzer/python/cvhOperaField.py)')
opts.parseArguments()
# TWO-TRACK DEFAULT IS THE Q-MATRIX ESTIMATOR. Under CgfQoPMode >= 1 the
# fluctuation model returns the UNTRUNCATED ionization second cumulant as the
# leg's q/p variance (G4UniversalFluctuationForExtrapolator.cc, the
# `cgfQoPMode() == 0 ? truncated : blockKappa2` branch) on the assumption that
# the maker substitutes the Fisher weight through setCgfOverride. Only the
# single-track maker does; this maker has no hooks, so the cfi default (1)
# would run the fit with a ~1e3-1e4x inflated ionization variance and pay
# ~10x for a block it never uses: on a 40-event smoke the masses differ by up
# to 13 MeV between the modes, at 8 min against 47 s.
if opts.CgfQoPMode < 0:
    opts.CgfQoPMode = 0
    print('[cvh] two-track driver: CgfQoPMode not given, defaulting to 0 '
          '(legacy truncated-Q); the two-track maker has no CGF override hooks')
if not opts.scalarPot3DInitFile and not opts.perModuleBfield:
    raise SystemExit(
        "scalarPot3DInitFile=<path> is required (coefficient dump file): "
        "the basis evaluator in globalCor needs it for chain-rule columns "
        "even when useOpera3D=True swaps the baseline field model.")

JPSI_TRIGGERS = [
    "HLT_Dimuon0_Jpsi_Muon",
    "HLT_Dimuon0er16_Jpsi_NoOS_NoVertexing",
    "HLT_Dimuon0er16_Jpsi_NoVertexing",
    "HLT_Dimuon10_Jpsi_Barrel",
    "HLT_Dimuon13_PsiPrime",
    "HLT_Dimuon16_Jpsi",
    "HLT_Dimuon20_Jpsi",
    "HLT_Dimuon8_PsiPrime_Barrel",
    "HLT_DoubleMu4_3_Bs",
    "HLT_DoubleMu4_3_Jpsi_Displaced",
    "HLT_DoubleMu4_JpsiTrk_Displaced",
    "HLT_DoubleMu4_PsiPrimeTrk_Displaced",
    "HLT_Mu7p5_Track2_Jpsi",
    "HLT_Mu7p5_Track3p5_Jpsi",
    "HLT_Mu7p5_Track7_Jpsi",
]

process = cms.Process("BENCH", Run2_2016)

process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.EventContent.EventContent_cff")
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.Reconstruction_cff")
process.load("Configuration.StandardSequences.EndOfProcess_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
process.load("Configuration.StandardSequences.GeometrySimDB_cff")

# Conditions the MC was produced with (CMSSW_10_6_20_patch1 production
# chain) -- alignment/CPE/beamspot consistent with the simulated detector,
# which is what a gen-closure fit must use.
process.GlobalTag = GlobalTag(process.GlobalTag, opts.globalTag, "")
process.GlobalTag.toGet = cms.VPSet(
    cms.PSet(
        record=cms.string("GeometryFileRcd"),
        tag=cms.string("XMLFILE_Geometry_2016_81YV1_Extended2016_mc"),
        label=cms.untracked.string("Extended"),
    ),
)
process.XMLFromDBSource.label = cms.string("Extended")

process.load("TrackPropagation.Geant4e.geantRefit_cff")

# --- Geant4e field-integration precision in the FIT --------------------------
# Josh: "really really really important" for the CVH momentum scale -- and it
# was only ever applied to the SIMULATION. geantRefit_cff builds geopro with
#     MagneticField = _g4SimHits.MagneticField.clone()
# i.e. the CFI DEFAULTS, which nothing here overrode. Measured 2026-08-08:
#     DeltaOneStepTracker      1e-4   (our SIM: 1e-5)   10x looser
#     DeltaIntersectionTracker 1e-6   (our SIM: 1e-6)   same
#     DeltaOneStep             1e-3   (our SIM: 1e-5)  100x looser
#     DeltaIntersection        1e-4   (our SIM: 1e-6)  100x looser
# So every CVH refit propagated at 10-100x looser precision than the simulation
# it is compared against. A chord error is a COHERENT trajectory displacement,
# not a random one, so it biases the momentum rather than broadening it -- the
# signature of the unexplained ~1e-4 single-track scale offset and the +4.5e-4
# J/psi two-track mass bias.
# Default True: matching the SIM is the physically defensible choice, and the
# flag exists so the change can be measured rather than assumed.
if opts.tightG4eStepper:
    _fsp = process.geopro.MagneticField.ConfGlobalMFM.OCMS.StepperParam
    _fsp.DeltaOneStepTracker = 1e-5
    _fsp.DeltaIntersectionTracker = 1e-6
    _fsp.DeltaOneStep = 1e-5
    _fsp.DeltaIntersection = 1e-6
from TrackPropagation.Geant4e.cvhMaster_cfi import CvhMasterPSet

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(opts.nEvents))

_paths = [p.strip() for p in opts.input.split(',') if p.strip()]
if opts.inputFileList:
    with open(opts.inputFileList) as _f:
        _paths += [l.strip() for l in _f if l.strip() and not l.startswith('#')]
assert _paths, "must set input=<paths> and/or inputFileList=<file> on the cmsRun command line"
# Accept local paths (prepend "file:") or xrootd URLs as-is.
_urls = [p if p.startswith(("root://", "file:")) else "file:" + p for p in _paths]
process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(*_urls),
    secondaryFileNames=cms.untracked.vstring(),
    # The condor MC production has a small tail of corrupt files (garbled
    # embedded provenance -> FormatIncompatibility at readFile_); skip
    # them instead of aborting the whole many-file job. Skipped files are
    # reported in the log. NOTE: this does NOT cover the
    # FormatIncompatibility case -- pre-scan the filelist (see
    # calibration_studies/pixelhits) and exclude those files.
    skipBadFiles=cms.untracked.bool(True),
    # Every condor job numbers its events from the same (run=1, lumi=1)
    # range, so distinct physics events collide in (run, lumi, event) and
    # the default duplicate check silently drops most of the sample.
    duplicateCheckMode=cms.untracked.string('noDuplicateCheck'),
)

if int(opts.skipEvents) > 0:
    assert len(_urls) == 1, (
        "skipEvents is only well-defined with exactly one input file per job "
        "(PoolSource skips across the concatenated fileNames list); got %d"
        % len(_urls))
    process.source.skipEvents = cms.untracked.uint32(int(opts.skipEvents))

if opts.eventsToProcess:
    process.source.eventsToProcess = cms.untracked.VEventRange(
        *[s.strip() for s in opts.eventsToProcess.split(',') if s.strip()])

process.options = cms.untracked.PSet(
    numberOfThreads=cms.untracked.uint32(int(opts.numberOfThreads)),
    numberOfStreams=cms.untracked.uint32(int(opts.numberOfThreads)),
    numberOfConcurrentLuminosityBlocks=cms.untracked.uint32(1),
)

# Per-stream CLHEP engine for the residual-maker. The Tier-3 MT path calls
# setG4RandomEngineForStream() at the top of every produce() to wire this
# engine into Geant4's thread-local RNG. Reproducible across thread counts
# because the framework derives per-stream seeds deterministically from the
# initialSeed below + stream index.
process.RandomNumberGeneratorService.globalCor = cms.PSet(
    initialSeed=cms.untracked.uint32(123456789),
    engineName=cms.untracked.string('HepJamesRandom'),
)

# Reduce log spam (every 100 events instead of every event).
process.MessageLogger.cerr.FwkReport.reportEvery = 100

process.offlineBeamSpot = cms.EDProducer("BeamSpotProducer")

# HLT pre-filter: drop events that don't pass any of the J/psi paths we
# also store decisions for. Saves the Geant4e/CVH cost on triggers we'd
# never analyse. throw=False so the filter tolerates menu changes across
# eras (any path missing in a given menu is silently skipped).
process.hltFilter = cms.EDFilter(
    "HLTHighLevel",
    HLTPaths=cms.vstring(*[t + "_v*" for t in JPSI_TRIGGERS]),
    eventSetupPathsKey=cms.string(""),
    andOr=cms.bool(True),     # OR over the path list
    throw=cms.bool(False),
    TriggerResultsTag=cms.InputTag("TriggerResults", "", "HLT"),
)

process.globalCor = cms.EDProducer(
    "ResidualGlobalCorrectionMakerTwoTrackG4e",
    src=cms.InputTag(opts.trackSrc),
    fitFromGenParms=cms.bool(bool(opts.fitFromGenParms)),
    fitFromSimParms=cms.bool(False),
    fillTrackTree=cms.bool(True),
    fillGrads=cms.bool(bool(opts.fillGrads)),
    # Low-rank factored Hessian storage (H = B^T B, nRank x nParms):
    # ~9x smaller than hesspackedv at 360 field modes; see
    # ResidualGlobalCorrectionMakerTwoTrackG4e.cc for the rank argument.
    fillGradsFactored=cms.untracked.bool(bool(opts.fillGradsFactored)),
    fillJac=cms.bool(bool(opts.fillJac)),
    fillRunTree=cms.bool(True),
    doGen=cms.bool(True),
    genParticles=cms.InputTag("genParticles"),
    pileupInfo=cms.InputTag("addPileupInfo"),
    doSim=cms.bool(bool(opts.doSimHits)),
    fitSimHitPositions=cms.untracked.bool(bool(opts.fitSimHitPositions)),
    # Gen matching (dR < 0.1, same charge, status-1 muons) is required both
    # to anchor fitFromGenParms and to reject combinatorial pairs.
    requireGen=cms.bool(True),
    doMuons=cms.bool(False),
    doMuonAssoc=cms.bool(False),
    doTrigger=cms.bool(bool(opts.doTrigger)),
    doRes=cms.bool(bool(opts.doRes)),
    exportStepRecords=cms.bool(bool(opts.exportStepRecords)),
    exportCfExponents=cms.bool(bool(opts.exportCfExponents)),
    exportCfGroupExponents=cms.bool(bool(opts.exportCfGroupExponents)),
    exportCfNucel=cms.bool(bool(opts.exportCfNucel)),
    cfKnockonJoint=cms.bool(bool(opts.cfKnockonJoint)),
    cfQopExact=cms.bool(bool(opts.cfQopExact)),
    cfQopLog=cms.bool(bool(opts.cfQopLog)),
    exportHitResBlocks=cms.bool(bool(opts.exportHitResBlocks)),
    exportMaterialNoise=cms.bool(bool(opts.exportMaterialNoise)),
    exportVarianceGrads=cms.bool(bool(opts.exportVarianceGrads)),
    varianceGradFamilies=cms.vuint32(*[int(x) for x in opts.varianceGradFamilies]),
    exportObjective=cms.bool(bool(opts.exportObjective)),
    varianceFDGlobalIdx=cms.int32(int(opts.varianceFDGlobalIdx)),
    varianceFDEps=cms.double(float(opts.varianceFDEps)),

    useIdealGeometry=cms.bool(bool(opts.useIdealGeometry)),
    bsConstraint=cms.bool(bool(opts.bsConstraint)),
    applyHitQuality=cms.bool(True),
    keepPixelEdgeHits=cms.bool(bool(opts.keepPixelEdgeHits)),
    pixelMinSizeX=cms.int32(int(opts.pixelMinSizeX)),
    fillHitDiagnostics=cms.bool(bool(opts.fillHitDiagnostics)),
    deweightPathoHits=cms.bool(bool(opts.deweightPathoHits)),
    pixelHitClassCorrections=cms.bool(bool(opts.pixelHitClassCorrections)),
    pixelLorentzParam=cms.bool(bool(opts.pixelLorentzParam)),
    lorentzWclean=cms.double(float(opts.lorentzWclean)),
    lorentzWsize1=cms.double(float(opts.lorentzWsize1)),
    lorentzWedge=cms.double(float(opts.lorentzWedge)),
    injectLorentzTan=cms.double(float(opts.injectLorentzTan)),
    injectLorentzWclean=cms.double(float(opts.injectLorentzWclean)),
    doVtxConstraint=cms.bool(bool(opts.doVtxConstraint)),
    minNdof=cms.int32(int(opts.minNdof)),
    minPairHits=cms.int32(int(opts.minPairHits)),
    minLegHits=cms.int32(int(opts.minLegHits)),
    exportVtxResidual=cms.bool(bool(opts.exportVtxResidual)),
    doMassConstraint=cms.bool(bool(opts.doMassConstraint)),
    massConstraint=cms.double(3.0969),
    massConstraintWidth=cms.double(1e-5),
    corFiles=cms.vstring(*( [opts.corFile] if opts.corFile else [] )),
    triggers=cms.vstring(*JPSI_TRIGGERS),
    MagneticFieldLabel=cms.string(""),
    # Scalar-potential B-field correction (parmtype-14, absolute-field
    # model). Initial coefficients + basis structure are loaded from a
    # coefficient dump file (mfs/dump_coeffs_for_cmssw.py output). The
    # dump's mode count determines nFieldModes -- use a 50-mode
    # ("custom50": lphi5-base + l=6,m=1; see mfs/CLAUDE.md) dump to keep
    # the per-event Hessian workspace small in MT runs.
    scalarPotentialInitFile=cms.string(opts.scalarPot3DInitFile),
    # Numerical-FD closure (debug only).
    runFDClosure=cms.bool(bool(opts.runFDClosure)),
    epsilonFDClosure=cms.double(float(opts.epsilonFDClosure)),
    debugPerIterDump=cms.bool(bool(opts.debugPerIterDump)),
    nIters=cms.uint32(int(opts.nIters)),
    edmConvergence=cms.double(float(opts.edmConvergence)),
    materialGroupsFile=cms.string(opts.materialGroupsFile),
    globalMaterialModel=cms.bool(bool(opts.globalMaterialModel)),
    perStepFieldModes=cms.bool(bool(opts.perStepFieldModes) and not opts.perModuleBfield),
    perModuleBfield=cms.bool(bool(opts.perModuleBfield)),
    localUpdate=cms.bool(bool(opts.localUpdate)),
    unscatteredExport=cms.bool(bool(opts.unscatteredExport)),
    injectFieldModes=cms.vint32(*opts.injectFieldModes),
    injectFieldModeValues=cms.vdouble(*opts.injectFieldModeValues),
    skipHitlessSurfaces=cms.bool(bool(opts.skipHitlessSurfaces) and bool(opts.globalMaterialModel)),
    outprefix=cms.untracked.string("globalcor"),
    # MT G4Error master: GlobalCache config for CvhMasterThread. The master
    # spawns a dedicated thread in initializeGlobalCache that builds DDDWorld
    # + master magnetic field BEFORE any TBB worker starts. Each per-stream
    # CvhWorker then attaches per-thread G4 state to it on first produce().
    # This replaces the geopro side-effect dependency that blocked
    # numberOfThreads >= 2 previously.
    #
    # Narrowed to muons -- this runner only propagates J/psi -> mu mu
    # daughters, so the rest of the canonical CVH particle set
    # (gamma, e+-, pi+-, K+-, p, anti_p) is skipped at physics-list
    # construction. Saves the per-thread ProcessManager + process
    # allocations for ~9 unused particles.
    CvhMaster=CvhMasterPSet.clone(Particles=cms.vstring("mu+", "mu-")),
)

# Candidate-driven pair building: use the persisted J/psi->mumu candidates
# of the TkAlJpsiX ALCARECO instead of the all-pairs legacy loop (the MC
# track collection also contains the other B daughters, e.g. the kaon).
if not opts.useLegacyPairLoop:
    process.globalCor.srcCandidates = cms.InputTag("ALCARECOTkAlJpsiXJpsiOnlyResonances")

# Bring up the labelled 3D field producer and rewire the consumers
# present in this driver (geopro, Geant4ePropagator, and our
# globalCor analyzer). Uses the scalar-potential ScalarPot3D model
# from scalar-potential field model. Independent from
# nano_cff.setup3DFieldForRefit (which assumes the full set of seven
# CVH-side consumers from the NanoAOD configuration).
if opts.useDefaultField:
    # Consume the unlabelled field MagneticField_cff already put in the
    # EventSetup -- VolumeBasedMagneticField 160812 with
    # useParametrizedTrackerField=True, i.e. OAE_1103l_071212 inside the
    # tracker. Nothing to instantiate: the empty label IS the default
    # producer's label. The CPEs likewise keep their default (empty) label,
    # so the Lorentz drift uses the same field as everything else.
    fieldlabel = ""
elif opts.useOpera3D:
    # OPERA/TOSCA volume-based map as the labelled baseline field (full 3D
    # grid in the tracker), routed into the CPEs; one implementation shared
    # with the NanoAOD customise (Analysis/HitAnalyzer/python/cvhOperaField.py).
    from Analysis.HitAnalyzer.cvhOperaField import setupOpera3DField
    fieldlabel = setupOpera3DField(process, version=opts.operaVersion)
elif not opts.useScalarPot3D:
    raise RuntimeError(
        "useScalarPot3D=False is no longer supported; the legacy non-thread-safe "
        "wrapper class is not part of this port. Use the ScalarPot3D model.")
else:
    if not opts.scalarPot3DInitFile:
        raise RuntimeError(
            "useScalarPot3D=True requires scalarPot3DInitFile to point "
            "at a coefficient dump file produced by mfs/dump_coeffs_for_cmssw.py")
    from MagneticField.ParametrizedEngine.parametrizedMagneticField_ScalarPot3D_cfi \
        import ParametrizedMagneticFieldProducer as ScalarPot3DMagneticFieldProducer
    process.ScalarPot3DMagneticFieldProducer = ScalarPot3DMagneticFieldProducer.clone()
    process.ScalarPot3DMagneticFieldProducer.parameters.InitFile = opts.scalarPot3DInitFile
    fieldlabel = "ScalarPot3DMf"
    process.ScalarPot3DMagneticFieldProducer.label = fieldlabel
process.geopro.MagneticFieldLabel = fieldlabel
process.Geant4ePropagator.MagneticFieldLabel = fieldlabel
# The Geant4 master is now the shared EventSetup product from
# cvhMasterESProducer (CvhMasterRecord), consumed by globalCor via esConsumes.
# It builds its master G4 field via SimG4Core's FieldBuilder on top of the same
# labelled magnetic field the propagator consumes.
from TrackPropagation.Geant4e.cvhMasterESProducer_cfi import cvhMasterESProducer
process.cvhMasterESProducer = cvhMasterESProducer.clone()
process.cvhMasterESProducer.MagneticFieldLabel = cms.string(fieldlabel)
# Activate the CVH-specific propagator path: instantiates the custom fluct
# (G4UniversalFluctuationForExtrapolator) and routes its table pointer via
# SetParticleAndCharge. Without this, computeErrorIoni dereferences a null
# fluct->table on the first event.
process.Geant4ePropagator.ForCVH = cms.bool(True)
process.Geant4ePropagator.PropagationDirection = cms.string(opts.propagationDirection)
process.Geant4ePropagator.PropagationPtotLimit = cms.double(float(opts.propagationPtotLimit))
# Gauss-Newton momentum floor for the refit step clamp, derived from the
# propagation limit unless given explicitly (see the option's help). The pair
# is echoed because the two are only correct together.
_clampFloor = (float(opts.clampMomentumFloor) if float(opts.clampMomentumFloor) > 0.
               else 1.25 * float(opts.propagationPtotLimit))
if _clampFloor <= float(opts.propagationPtotLimit):
    raise RuntimeError(
        "clampMomentumFloor (%g GeV) must be ABOVE propagationPtotLimit (%g GeV): "
        "the Gauss-Newton clamp exists to keep the state out of the propagator's "
        "refusal region." % (_clampFloor, float(opts.propagationPtotLimit)))
process.globalCor.clampMomentumFloor = cms.double(_clampFloor)
print("[cvh] effective: PropagationPtotLimit=%g GeV, clampMomentumFloor=%g GeV"
      % (float(opts.propagationPtotLimit), _clampFloor))
# Relative step damping + chi2 backtracking on top of the absolute momentum
# floor; see the option help. maxMomentumStepFactor<=1 together with
# stepBacktracking=False leaves the floor as the only bound.
process.globalCor.maxMomentumStepFactor = cms.double(float(opts.maxMomentumStepFactor))
process.globalCor.stepBacktracking = cms.bool(bool(opts.stepBacktracking))
process.globalCor.maxChi2Backtrack = cms.uint32(int(opts.maxChi2Backtrack))
process.globalCor.stepBacktrackFromIter = cms.uint32(int(opts.stepBacktrackFromIter))
process.globalCor.armijoC = cms.double(float(opts.armijoC))
process.globalCor.armijoSlack = cms.double(float(opts.armijoSlack))
print("[cvh] effective: maxMomentumStepFactor=%g, stepBacktracking=%s "
      "(fromIter=%d, maxChi2Backtrack=%d, armijoC=%g, armijoSlack=%g)"
      % (float(opts.maxMomentumStepFactor), bool(opts.stepBacktracking),
         int(opts.stepBacktrackFromIter), int(opts.maxChi2Backtrack),
         float(opts.armijoC), float(opts.armijoSlack)))
# After every explicit propagator assignment above, so a command-line switch
# wins over the driver's own defaults and the effective state is echoed once.
cvhSwitches.apply(process, opts)
process.globalCor.MagneticFieldLabel = cms.string(fieldlabel)

# geopro is removed: CvhMasterThread (residual-maker GlobalCache) now
# owns the G4 world / master magnetic field setup in an MT-safe way.
# See TrackPropagation/Geant4e/{interface,src}/CvhMaster*.
if opts.applyHltFilter:
    process.reconstruction_step = cms.Path(
        process.hltFilter * process.offlineBeamSpot * process.globalCor
    )
else:
    process.reconstruction_step = cms.Path(
        process.offlineBeamSpot * process.globalCor
    )
process.schedule = cms.Schedule(process.reconstruction_step)

from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

from FWCore.Modules.logErrorHarvester_cff import customiseLogErrorHarvesterUsingOutputCommands
process = customiseLogErrorHarvesterUsingOutputCommands(process)

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
