Benchmark tests implemented:
- ElectrolytePotential::UpdatePotential
- ElectrodePotential::UpdatePotential

Benchmark tests planned (but not yet implemented):
- ElectrolyteDiffusion::UpdateConcentration
- ElectrodeDiffusion::UpdateConcentration
- ElectrodeCahnHilliard::UpdateConcentration

Other Tests we should do, need to plan how to do them:
- TiffReader
- Test if "islands" are still in geometry
- probably at least one test for each source file...
- do the domain parameters and interfaces make sense?
    - AvP_Pairs? Weights?
- should do some 3d input files
- should check if tests work in parallel with multiple cpus or gpus
- should check if AMR works
- maybe do some more simple multi-particle tests?


