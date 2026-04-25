# PCDD Crack Dataset and Generation Pipeline

![Overview](Overview.png)

*Figure: Physics-guided PCDD crack generation pipeline.*

## Overview

This repository provides a physics-guided crack generation framework based on a PCDD (probabilistic crack diffusion-driven) pipeline, together with a representative subset of crack skeleton data and realistic crack images.

The framework includes:
- Physics-based crack skeleton generation (MEPDG-inspired model)
- Stochastic crack evolution (PCDD)
- Realistic crack image rendering

## Structure

code/ – PCDD pipeline (Python) and skeleton generation (MATLAB)  
data/ – real skeletons, generated skeletons, and rendered crack images  

## Data

This repository contains a **representative subset** of the dataset for demonstration and reproducibility.

Each case includes:
- real_skeleton (ground truth)
- pcdd_skeleton (model output)
- rendered_cracks (visualization)

All files follow consistent naming, e.g.:
case_001, case_002, ...

## Usage

MATLAB (generate skeletons):
generate_skeleton

Python (PCDD pipeline):
python code/pcdd_pipeline.py prepare  
python code/pcdd_pipeline.py train  
python code/pcdd_pipeline.py infer  

## Workflow

Physics model → skeleton → PCDD → generated skeleton → rendering → realistic crack

## Notes

- Only a subset of the dataset is provided  
- The subset is sufficient to reproduce the pipeline behavior  
- Random seeds are fixed for reproducibility  

## License

For academic research use only.