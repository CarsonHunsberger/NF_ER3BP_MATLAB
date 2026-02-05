# ER3BP Normal Form Code (MATLAB)

This project contains all of the data an functions necessary for transforming between Cartesian ER3BP states, normal form states, and action-angle states for both the Birkhoff and resonant normal forms for libration points $L_1$ and $L_2$.

## Installation

This code is designed to run "out of the box", and has been verified to work on MATLAB versions 2022b and later.

To install, simply download this repository and extract it to wherever you'd like.

To access the NF_CR3BP functions from other folders, right click on the "NF_ER3BP_MATLAB" folder while in MATLAB and select "Add to path > Selected folders" or use the pathtool to add it to path permanently.


## Capabilities

1. Two systems (for now)
    - Earth-Moon
    - Sun-Earth
2. Two normal forms
    - Birkhoff
    - Resonant
3. Two libration points
    - $L_1$
    - $L_2$

All normal form approximations are of degree 10, with Fourier coefficients truncated at magnitudes below 1e-12. Please reach out (carsonhunsberger@gmail.com) if you'd like data for a different system, not all could be included in this repo due to storage constraints.

## Getting Started

Tutorial.m has been included to provide an introduction to all of the functions included in this project.  
It is highly recommended to read through the comments and try running and fiddling with the examples.

For a higher-level view of the functionality offered, refer to the following diagram.

![Structure of normal form code](/NFStructure.png)

All of the functions have explanatory comments, meaning that typing `help <function name>` in MATLAB's command line will provide additional details.

## Important Notes

It is recommended that you familiarize yourself with the CR3BP toolbox, since the two have much in common. The ER3BP transformations take quite a bit longer, meaning that learning how to use the toolbox from scratch will be a bit more tedious.

Also, if you are already using the CR3BP toolbox and would like to try this one out, make sure to remove the NF_CR3BP_MATLAB and NF_CR3BP_MATLAB/functions directories from your MATLAB path. This can be done either by right clicking the individual folders in MATLAB and selecting "Remove from path" or by calling the `rmpath`  function. I have to do this quite a bit since I'm often jumping back and forth between the CR3BP and ER3BP!
