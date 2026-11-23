# marangoni

additiveFoam with the `marangoni` condition on the top of a closed 1 mm x
0.2 mm slot (tau = 0.4 Pa, zero gravity), compared with the Stokes flow of the
same slot.

    ./Allrun

writes `marangoni.png` and prints the error: 0.19% at mid-slot, 0.57% over the
velocity field.
