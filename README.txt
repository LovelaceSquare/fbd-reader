# fbd-reader: Read FLIMbox FBD Files (MATLAB)

Reads fluorescence lifetime images saved as `.fbd` files by an ISS/SimFCS
FLIMbox and returns the photon counts per pixel, phase bin and channel.

---

## Overview

An FBD file is not an image: it is the stream of 16-bit words sent by the
FLIMbox while the scanner moves. `fbd_reader`:

- Reads the acquisition settings from the file header
- Decodes the time, phase and channel of each photon
- Finds the complete scanner frames and adds them up
- Corrects the small mismatch between the scanner and FLIMbox clocks

---

## Supported files

- 16-bit data, **2 channels, 4 windows, second harmonic**, square images,
  with the settings stored in the file header

Any other variant stops with an error instead of returning a wrong image.

---

## Inputs

- `filename` (text): Path of the `.fbd` file
- `'LaserFactor'` (scalar, optional): Clock correction. By default it is
  refined from the measured frame durations
- `'Frames'` (vector, optional): Complete frames to add up. Default: all

## Outputs

- `H` (uint32): Photon counts `[lines x columns x 64 phase bins x 2 channels]`
- `info` (struct): Settings of the file and values used
- `photons` (struct): Decoded stream (`bins`, `times`, `markers`)

---

## Usage Example

    [H, info] = fbd_reader('04NIH3T3_LAURDAN_000$CC0Z.fbd');

    % Intensity image of channel 1
    imagesc(sum(H(:,:,:,1), 3)); axis image; colorbar

    % Phase histogram of the whole image, channel 1
    plot(info.phase, squeeze(sum(sum(H(:,:,:,1), 1), 2)))

    % Matrix for multivariate analysis: pixels x phase bins
    D = double(reshape(H(:,:,:,1), [], 64));

---

## Read this before computing lifetimes

The 64 bins are **phases, not a directly measured decay**: the histogram
includes the response of the detection windows and an arbitrary phase offset.
Lifetimes need a reference of known lifetime measured with the same settings.
This function does not calibrate the data or subtract any background.

---

## Validation

`test_fbd_reader.m` writes a synthetic file with known photons and checks that
each one comes back in its pixel, bin and channel. It needs no external data.

The function was also compared with fbdfile 2026.11.5 (Python) on the three FBD
files of https://doi.org/10.5281/zenodo.16894639 (64 million words). Times,
phase bins, frames and final images were identical.

---

## Installation

### Prerequisites
- MATLAB R2018b or later (tested on R2024a)
- No additional toolboxes required

### Setup

1. Save `fbd_reader.m` into a directory on your MATLAB path.
2. Add the folder:

        addpath('path/to/your/functions');

The file is read into memory: allow about 40 times its size in free RAM.

---

## License

Released under the **MIT License** (see `LICENSE`).

The decoding is adapted from **fbdfile**, by Christoph Gohlke, under the
BSD-3-Clause license. Keep `THIRD_PARTY_NOTICES.txt` with any copy.

---

## Authors

- **Adrián Gómez-Sánchez**
- **Created**: December 24, 2026

If you use this reader, please also cite fbdfile:
https://github.com/cgohlke/fbdfile

---

## Changelog

- **v1.0 (2026-12-24)**: Initial release

---

## Keywords

- Fluorescence lifetime imaging (FLIM)
- FLIMbox
- FBD
- SimFCS
- Phasor
- File reader
- MATLAB
