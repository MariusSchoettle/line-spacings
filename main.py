# Importing packages
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
import numpy as np

# Importing modules
from utils import DataLoaderConc, DataLoaderPos
from profiler import ProfilesConc, ProfilesPos


# Top level directory of experiment
EXPERIMENT_PATH = Path("example_directory")
EXPERIMENT_TYPE = "position"  # Valid options are "concentration" or "position"

if EXPERIMENT_TYPE == "concentration":
    # Loading filenames from subdirectories of raw data folder
    data = DataLoaderConc(EXPERIMENT_PATH / "raw_data")
    samples = data.sample_names
    concentrations = data.concentrations

    # Analyze optical micrographs
    profiles = ProfilesConc(
        folder_path=EXPERIMENT_PATH, concentrations=concentrations, samples=samples
    )
    final_results = profiles.analyze_micrographs()

    # Plotting and saving final data
    fig, ax = plt.subplots()
    for conc in concentrations:
        x = np.asarray(final_results[conc][0])
        y = final_results[conc][1]
        std = final_results[conc][2]
        ax.errorbar(
            x, y, std, label=conc, marker="o", markersize=8, linestyle="none", capsize=4
        )

        df = pd.DataFrame({"pumprate": x, "spacing": y, "std": std})
        df.to_csv(EXPERIMENT_PATH / "evaluation" / f"{conc}_results.csv")

    ax.set_xlabel("Pumping rate [ml/h]")
    ax.set_ylabel("Spacing [µm]")
    fig.savefig(EXPERIMENT_PATH / "evaluation" / "rates_v_spacing.png")


elif EXPERIMENT_TYPE == "position":
    # Loading filenames from subdirectories of raw data folder
    data = DataLoaderPos(EXPERIMENT_PATH / "raw_data")
    samples = data.sample_names

    # Analyze optical micrographs
    profiles = ProfilesPos(folder_path=EXPERIMENT_PATH, samples=samples)
    spacings, stds = profiles.analyze_micrographs()

    # Plotting and saving final data
    fig, ax = plt.subplots()
    x = samples.keys()
    y = spacings
    std = stds
    ax.errorbar(x, y, std, marker="o", markersize=8, linestyle="none", capsize=4)
    ax.set_xlabel("Position")
    ax.set_ylabel("Spacing [µm]")
    fig.savefig(EXPERIMENT_PATH / "evaluation" / "position_v_spacing.png")

    df = pd.DataFrame({"position": x, "spacing": y, "std": std})
    df.to_csv(EXPERIMENT_PATH / "evaluation" / "results.csv")

else:
    print("Invalid experiment type!")
