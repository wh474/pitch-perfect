| Check | Expected | Actual | Pass/Fail |
|---|---|---|---|
| 5 (b738) final value, scipy step vs G(0) | -1.047783 deg | -1.047778 deg | Pass |
| R (b738ph) DC gain equals full model | -1.047783 | -1.047783 | Pass |
| R Nelson phugoid as elevator model has wrong-sign G(0) | sign opposite to -1.048 | 0.0322 | Pass |
| 7 (b737) G(jw): printed deg model vs rad model | rel. diff < 1e-12 | 0.0e+00 | Pass |
| 7 (b737) -A14 (per deg) x 180/pi = g cos(alpha0) | 32.1190 ft/s^2 | 32.1190 ft/s^2 | Pass |
| 4a (ctms3) closed-form G(s) vs scipy ss2tf | rel. err < 1e-6 | 2.5e-15 | Pass |
| 7 (b747) SI vs English-unit poles | rel. diff < 1e-2 (source rounding) | 4.7e-04 | Pass |
| 7 (b747) SI vs English-unit G(jw) | rel. diff < 1e-2 (source rounding) | 1.1e-03 | Pass |
| 5 (ctms3) ramp slope, scipy step vs s*G(s)|s=0 | 0.192541 deg/s | 0.192541 deg/s | Pass |
| 5 (b747) final value, scipy step vs G(0) | -0.923022 deg | -0.923022 deg | Pass |
| 4R short-period closed form vs MATLAB | diff < 1e-4 | 1.1e-16 | Pass |
| 4R Nelson phugoid closed form vs MATLAB | diff < 1e-4 | 0.0e+00 | Pass |
| 4R Lanchester estimate vs MATLAB | diff < 1e-4 | 0.0e+00 | Pass |
| 4 (ctms3) poles vs MATLAB eig | |diff| < 1e-4 | 0.0e+00 | Pass |
| 4 (ctms3) wn vs MATLAB damp | rel. diff < 1e-4 | 2.3e-16 | Pass |
| 4 (ctms3) zeta vs MATLAB damp | |diff| < 1e-4 | 5.6e-17 | Pass |
| 4 (ctms3) |G(jw)| at w = 0.01,0.1,1,10 | rel. diff < 1e-4 | 2.2e-15 | Pass |
| 4 (ctms3) angle G(jw) at w = 0.01,0.1,1,10 | |diff| < 1e-4 deg | 5.7e-14 deg | Pass |
| 4 (ctms3) TF coefficients vs MATLAB tf | rel. diff < 1e-4 | num 2.5e-15, den 0.0e+00 | Pass |
| 4 (b747) poles vs MATLAB eig | |diff| < 1e-4 | 4.7e-16 | Pass |
| 4 (b747) wn vs MATLAB damp | rel. diff < 1e-4 | 6.2e-16 | Pass |
| 4 (b747) zeta vs MATLAB damp | |diff| < 1e-4 | 2.3e-16 | Pass |
| 4 (b747) |G(jw)| at w = 0.01,0.1,1,10 | rel. diff < 1e-4 | 8.8e-15 | Pass |
| 4 (b747) angle G(jw) at w = 0.01,0.1,1,10 | |diff| < 1e-4 deg | 4.3e-13 deg | Pass |
| 4 (b747) TF coefficients vs MATLAB tf | rel. diff < 1e-4 | num 6.2e-16, den 8.9e-16 | Pass |
| 4 (b737) poles vs MATLAB eig | |diff| < 1e-4 | 9.5e-16 | Pass |
| 4 (b737) wn vs MATLAB damp | rel. diff < 1e-4 | 7.2e-16 | Pass |
| 4 (b737) zeta vs MATLAB damp | |diff| < 1e-4 | 2.1e-15 | Pass |
| 4 (b737) |G(jw)| at w = 0.01,0.1,1,10 | rel. diff < 1e-4 | 1.0e-15 | Pass |
| 4 (b737) angle G(jw) at w = 0.01,0.1,1,10 | |diff| < 1e-4 deg | 5.7e-14 deg | Pass |
| 4 (b737) TF coefficients vs MATLAB tf | rel. diff < 1e-4 | num 8.9e-16, den 5.8e-16 | Pass |
| 4 (b738) poles vs MATLAB eig | |diff| < 1e-4 | 4.6e-16 | Pass |
| 4 (b738) wn vs MATLAB damp | rel. diff < 1e-4 | 8.7e-16 | Pass |
| 4 (b738) zeta vs MATLAB damp | |diff| < 1e-4 | 8.9e-16 | Pass |
| 4 (b738) |G(jw)| at w = 0.01,0.1,1,10 | rel. diff < 1e-4 | 3.1e-15 | Pass |
| 4 (b738) angle G(jw) at w = 0.01,0.1,1,10 | |diff| < 1e-4 deg | 2.0e-13 deg | Pass |
| 4 (b738) TF coefficients vs MATLAB tf | rel. diff < 1e-4 | num 8.5e-16, den 3.7e-16 | Pass |
| 4 (b738sp) poles vs MATLAB eig | |diff| < 1e-4 | 2.3e-16 | Pass |
| 4 (b738sp) wn vs MATLAB damp | rel. diff < 1e-4 | 1.4e-16 | Pass |
| 4 (b738sp) zeta vs MATLAB damp | |diff| < 1e-4 | 5.6e-17 | Pass |
| 4 (b738sp) |G(jw)| at w = 0.01,0.1,1,10 | rel. diff < 1e-4 | 1.0e-15 | Pass |
| 4 (b738sp) angle G(jw) at w = 0.01,0.1,1,10 | |diff| < 1e-4 deg | 0.0e+00 deg | Pass |
| 4 (b738sp) TF coefficients vs MATLAB tf | rel. diff < 1e-4 | num 6.8e-16, den 1.9e-16 | Pass |
| 4 (b738ph) poles vs MATLAB eig | |diff| < 1e-4 | 3.9e-18 | Pass |
| 4 (b738ph) wn vs MATLAB damp | rel. diff < 1e-4 | 0.0e+00 | Pass |
| 4 (b738ph) zeta vs MATLAB damp | |diff| < 1e-4 | 4.9e-17 | Pass |
| 4 (b738ph) |G(jw)| at w = 0.01,0.1,1,10 | rel. diff < 1e-4 | 8.5e-16 | Pass |
| 4 (b738ph) angle G(jw) at w = 0.01,0.1,1,10 | |diff| < 1e-4 deg | 2.8e-14 deg | Pass |
| 4 (b738ph) TF coefficients vs MATLAB tf | rel. diff < 1e-4 | num 4.4e-17, den 7.8e-18 | Pass |
| 5 (b737) final value, scipy step vs G(0) | -2.660454 deg | -2.660454 deg | Pass |
