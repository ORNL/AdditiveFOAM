# rayTracer

Ray-traced absorption of additiveVoFFoam (`maxReflections` in the
`absorption` dictionary) on a sphere of 16 cells resting on a plate, under a
vertical flat-top beam with Fresnel absorption, compared with the exact
absorbed power of specular reflection. One step, in parallel on 4 processors
and in serial.

    ./Allrun

prints the absorbed part of the beam on the sphere and in total against the
exact answer, and whether the parallel and serial runs agree: sphere +0.23%,
total 0.4251 against 0.4234 to 0.4246 (the excess on the sphere), deposited
equal to absorbed, equal.
