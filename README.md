## Processing microscopy images of gratings

- Project for analyzing optical microscopy data (.jpg files) obtained from self assembled gratings measured during my postdoctoral research. Equidistant lines are
evaluated regarding mean and standard deviation of the spacing.

- Method: Grayscale profiles are obtained from the images
(assumes vertical orientation of lines in images). Applies an FFT to approximate spacing, which is then used to smooth
the noisy data with a savitzky golay filter. From the smoothed profile, peak positions are determined, the spacing
between these is calculated, and if in a reasonable range (determined again by the fft), added to a results list.

### Contents
- utils.py: contains dataloader classes for automatically extracting experimental parameters
- profiler.py: contains classes used for evaluating microscopy images and saving production files and results
- main.py: evaluates data and saves results both as .csv and .png

### Prerequisites
- Python 3.13+
- Dependencies listed in pyproject.toml

### Usage
- In main.py, change EXPERIMENT_PATH to directory containing the raw_data folder. change EXPERIMENT_TYPE to either "concentration", or "position"
- Run main script: ```python main.py```