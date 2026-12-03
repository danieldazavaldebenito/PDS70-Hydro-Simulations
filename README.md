# PDS 70 Simulations
Vortex, shoulder and alpha-profile setups for PDS 70.

PDS70_shoulder contains the shoulder setup outputs shown in the appendix. It has two outputs, 403 and 406, which have similar configuration to the observations. In addition, a "zoom" folder where there are more outputs between these orbits in order to match the planet's position. The output used to analyse the hydro is 406, and to create the RT is 418 in the zoom folder.

PDS70_vortex contains the vortex (and small shoulder) setup outputs shown in the main text. It contains the analyzed hydro and RT output, along with the initials.

PDS70_alphaprofile contains the analyzed snapshot with both structures for a transition of 4.5 au. Within this folder, you can find the intensity radial and azimuthal profiles for the model we did not include in the article. 3.5 and 3.9 stands for the grain size distribution used in the RT calculations for comparison.

setups/gasaccretion folder contains the global setup for both vortex and shoulder models. In addition, it contains the gas accretion implementation.

setups/alphaprofile contains the gas accretion together with the alpha-profile implementation. The parameters to control the profile are AlphaInner, AlphaOuter, AlphaTransition and AlphaWidth.

src contains all the archives that we changed in FARGO3D along the course of the PDS 70 modelling. Mainly it was changed to implement the gas accretion and radial alpha-profile. Also, it contains the updates made by Philipp Weber in order to conduct the simulations presented in Weber et al 2019 (https://ui.adsabs.harvard.edu/abs/2019ApJ...884..178W/abstract). 

If you have any questions please don't hesitate to contact me: daniel.valdebenito@nbi.ku.dk
