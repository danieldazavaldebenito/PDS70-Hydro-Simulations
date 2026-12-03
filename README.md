# PDS70 Simulations
Vortex and shoulder setups for PDS 70.

PDS70_70_shoulder contains the shoulder setup outputs shown in the appendix. It has two outputs, 403 and 406, which have similar configuration to the observations. In addition, a "zoom" folder where there are more outputs between these orbits in order to match the planet's position. The output used to analyse the hydro is 406, and to create the RT is 418 in the zoom folder.

PDS70_70_vortex contains the vortex (and small shoulder) setup outputs shown in the main text. It contains the analyzed hydro and RT output, along with the initials. 

gasaccretion_new containst the global setup for both of the previous models. In addition, it contains the gas accretion implementation.

src contains all the archives that we changed in FARGO3D along the course of the PDS 70 modelling. Mainly it was changed in order to implement the gas accretion. Also, contains the updates made by Philipp Weber in order to conduct the simulations presented in Weber et al 2019 (https://ui.adsabs.harvard.edu/abs/2019ApJ...884..178W/abstract). 
