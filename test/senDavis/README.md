# senDavis

The Sen and Davis (1982) thermocapillary slot for additiveVoFFoam: 0.2 mm of
liquid under 0.3 mm of gas in a closed 1 mm slot (tau = 0.4 Pa,
sigma = 0.01 N/m, zero gravity), compared with the surface deflection of the
Stokes flow of the same slot. Wirth et al. (2022), table 6, gives wall heights
Y/w = 0.188 / 0.213.

    ./Allrun

writes `senDavis.png` and prints the wall heights and the profile error.

Not yet verified: the deflection has not converged to the reference.
