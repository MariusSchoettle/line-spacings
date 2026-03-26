import numpy as np
import pandas as pd
import skimage as ski
from pathlib import Path
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter, find_peaks


PIXELS_TO_MICROMETER = 0.0698  # ratio for 50x on Leica
Y_COORD = 2000  # y-coordinate in middle of image
X_COORD_START = 500  # left x-boundary of image
X_COORD_END = 5500  # right x-boundary of image

FFT_LOWER = 0.05  # lower frequency boundary corresponding to 20 µm
FFT_UPPER = 2  # upper frequency boundary corresponding to 500 nm


class Profiler:
    """
    Characterizing a single microscopy image with a pattern of parallel lines oriented vertically.

    Input:
        filename: Path, relative path of microscopy image
        num_intervals: int, measurement area separated into intervals for stable analysis
        linewidth: int, width in pixels for averaging the profile
    Properties:
        profiles: 2D-array, profiles obtained from greyscale image for all intervals
        positions: 2D-array, x-positions for each profile in µm
    """

    def __init__(self, filename, num_intervals=2, linewidth=1000):
        self.image = ski.io.imread(filename)
        self.image_greyscale = ski.color.rgb2gray(self.image)
        self.linewidth = linewidth

        # x,y-coords of measurement intervals
        self.intervals = []
        for i in range(num_intervals):
            x_step = (X_COORD_END - X_COORD_START) / num_intervals
            x_coords = [X_COORD_START + i * x_step, X_COORD_START + (i + 1) * x_step]
            self.intervals.append([(Y_COORD, x_coords[0]), (Y_COORD, x_coords[1])])

        # Measure and baseline correct greyscale profiles
        self.profiles = []  # profiles of greyscale values
        self.positions = []  # x-values of profiles
        for _, coordinates in enumerate(self.intervals):
            # raw profile
            temp_profile = ski.measure.profile_line(
                self.image_greyscale,
                src=(coordinates[0]),
                dst=(coordinates[1]),
                linewidth=self.linewidth,
            )

            # x-position values
            starting_position = coordinates[0][1] * PIXELS_TO_MICROMETER
            positions = np.arange(
                starting_position,
                starting_position + len(temp_profile) * PIXELS_TO_MICROMETER,
                step=PIXELS_TO_MICROMETER,
            )

            # Baseline correction (linear)
            linear_fit = np.polyfit(positions, temp_profile, 1)
            baseline = linear_fit[1] + linear_fit[0] * positions
            temp_profile -= baseline

            # Save to lists
            self.profiles.append(temp_profile)
            self.positions.append(positions)

    def annotate_image(self):
        """
        returns a greyscale image with annotations showing the
        measurement intervals with their corresonding width
        """
        extent = [
            0,
            len(self.image[0]) * PIXELS_TO_MICROMETER,
            len(self.image) * PIXELS_TO_MICROMETER,
            0,
        ]
        fig, ax = plt.subplots()
        ax.imshow(
            self.image_greyscale,
            extent=extent,
        )
        for index, interval in enumerate(self.intervals):
            color = ["tab:blue", "tab:orange"][index % 2]
            x, y = (
                [i[1] * PIXELS_TO_MICROMETER for i in interval],
                [i[0] * PIXELS_TO_MICROMETER for i in interval],
            )

            ax.plot(
                x,
                y,
                color=color,
                lw=self.linewidth * PIXELS_TO_MICROMETER,
                alpha=0.8,
                solid_capstyle="butt",
            )
            ax.text(np.mean(x) - 5, y[0] - 10, str(index + 1))
            ax.set_xlabel("x-position [µm]")
            ax.set_ylabel("y-position [µm]")
        return fig, ax

    def spacing_from_fft(self, profile):
        """
        Takes in a single profile, does a fast Fourier Transform to obtain spatial frequency and spacing
        Input:
            profile: 1D-array, single profile
        Output:
            spacing: float
        """
        fft = np.abs(np.fft.fft(profile))
        freq = np.fft.fftfreq(len(profile), d=PIXELS_TO_MICROMETER)
        index_lower_bound = np.argmin(np.abs(freq - FFT_LOWER))
        index_upper_bound = np.argmin(np.abs(freq - FFT_UPPER))
        index_max = np.argmax(fft[index_lower_bound:index_upper_bound])
        return 1 / freq[index_lower_bound:index_upper_bound][index_max]

    def spacings_from_profile(self, profile):
        """
        Takes in a single profile, obtains a list of spacings by smoothing and then determining peaks
        Uses the spacing_from_fft method to determine a minimum value of spacings for find_peaks and
        an appropriate window_length for the savgol_filter
        Input:
            profile: 1D-array, single profile
        Output:
            spacing_list: 1D-array, spacing values as floats
            profile_smooth: 1D-array, profile after smoothing with SavGol filter
            peaks: 1D-array, indices of peak maxima used for spacing calculation
        """
        fft_distance = self.spacing_from_fft(profile)
        min_height = np.mean(profile)
        # Smoothing window size depends on spacing, spacing is approximated from fft
        window = int(fft_distance) * 6 + 1  # Manually optimized

        profile_smooth = savgol_filter(profile, window_length=window, polyorder=1)
        peaks, _ = find_peaks(
            profile_smooth, width=fft_distance * 0.7, height=min_height
        )
        spacing_list = []
        for i in range(len(peaks) - 1):
            spacing_temp = (peaks[i + 1] - peaks[i]) * PIXELS_TO_MICROMETER
            if fft_distance * 0.8 < spacing_temp < fft_distance * 1.2:
                spacing_list.append(spacing_temp)
        return spacing_list, profile_smooth, peaks

    def get_spacings(self, method="direct"):
        """
        Get spacings of all intervals measured in the microscopy image with either fft or direct measurement
        Output:
            fft:
                spacings: 1D-array, spacings with length == intervals
            direct:
                spacings: 1D-array, spacings for all intervals
                interval_indices: 1D-array, indicating from which interval each spacing stems
                profiles_smoothed: 2D-array, smoothed profiles for all intervals
                peak_lists: 2D-array, peak-indices for all intervals
        """
        if method == "fft":
            spacings = np.array([self.spacing_from_fft(i) for i in self.profiles])
            return spacings
        elif method == "direct":
            spacings = np.asarray([])
            profiles_smoothed = []
            peak_lists = []
            interval_indices = np.asarray([])
            for idx, profile in enumerate(self.profiles):
                spacing_list, profile_smooth, peaks = self.spacings_from_profile(
                    profile
                )
                spacings = np.append(spacings, spacing_list)
                profiles_smoothed.append(profile_smooth)
                peak_lists.append(peaks)
                interval_indices = np.append(
                    interval_indices, np.asarray([idx + 1] * len(spacing_list))
                )
            return spacings, profiles_smoothed, peak_lists, interval_indices


class ProfilesConc:
    """
    Measures profiles of microscopy images for all given concentrations and immersion rates.
    Args:
        folder_path (Path): folder including a raw_data subdirectory
        concentrations (list): all given concentrations
        samples (dict): for each concentration and rate provides file names

    """

    def __init__(self, folder_path: Path, concentrations: list, samples: dict):
        self.folder_path = folder_path
        self.concentrations = concentrations
        self.samples = samples

    def analyze_micrographs(self):
        """
        Returns dictionary with mean spacing and std for each concentration and pumprate
        """
        # Dictionary for storing results
        final_results = {conc: [] for conc in self.concentrations}

        for concentration in self.concentrations:
            final_spacings = []
            final_std = []
            pumprates = list(self.samples[concentration].keys())

            for pumprate in pumprates:
                # Create folder to save evaluated data
                save_folder = (
                    self.folder_path / "evaluation" / concentration / f"{pumprate}mlh"
                )
                if not save_folder.is_dir():
                    save_folder.mkdir(parents=True, exist_ok=True)

                temp_spacings = np.asarray([])
                for rate_index, filename in enumerate(
                    self.samples[concentration][pumprate]
                ):
                    file_path = self.folder_path / "raw_data" / concentration / filename
                    profiler = Profiler(filename=file_path)
                    spacings, profiles_smoothed, peaks_lists, interval_indices = (
                        profiler.get_spacings()
                    )

                    # Append all spacings from current image
                    temp_spacings = np.append(temp_spacings, spacings)

                    # Create and save image with measured areas
                    fig, ax = profiler.annotate_image()
                    fig.savefig(save_folder / f"{rate_index + 1}_image.jpg", dpi=300)
                    plt.close()

                    # Save spacings with respective interval-indices as .csv-file
                    df = pd.DataFrame(
                        {"spacings": spacings, "interval": interval_indices}
                    )
                    df.to_csv(save_folder / f"{rate_index + 1}_spacings.csv")

                    # Save profile, smoothed profile, and peak positions as plot for each interval
                    for profile_index, profile in enumerate(profiler.profiles):
                        positions = profiler.positions[profile_index]
                        profile_smooth = profiles_smoothed[profile_index]

                        fig, ax = plt.subplots()
                        ax.plot(positions, profile, zorder=0)
                        ax.plot(positions, profile_smooth, zorder=1)
                        peaks = peaks_lists[profile_index]
                        ax.scatter(
                            [positions[i] for i in peaks],
                            [profile_smooth[i] for i in peaks],
                            color="red",
                            zorder=2,
                            s=4,
                        )
                        ax.set_xlabel("x-position [µm]")
                        ax.set_ylabel("greyscale value")
                        fig.savefig(
                            save_folder
                            / f"{rate_index + 1}_profile{profile_index}.jpg",
                            dpi=300,
                        )
                        plt.close()

                # Calculate data points for final plot
                final_spacings.append(np.mean(temp_spacings))
                final_std.append(np.std(temp_spacings))

            final_results[concentration].append(pumprates)
            final_results[concentration].append(final_spacings)
            final_results[concentration].append(final_std)

        return final_results


class ProfilesPos:
    """
    Measures profiles of microscopy images for all given positions.
    Args:
        folder_path (Path): folder including a raw_data subdirectory
        samples (dict): for position provides a file name

    """

    def __init__(self, folder_path: Path, samples: dict):
        self.folder_path = folder_path
        self.samples = samples
        self.positions = samples.keys()

    def analyze_micrographs(self):
        """
        Returns lists with mean spacings and standard deviations
        """

        # Create folder to save evaluated data
        save_folder = self.folder_path / "evaluation" / "production_files"
        if not save_folder.is_dir():
            save_folder.mkdir(parents=True, exist_ok=True)

        # Dictionary for storing results
        spacing_res = []
        std_res = []

        for position in self.positions:
            filename = self.samples[position]

            file_path = self.folder_path / "raw_data" / filename
            profiler = Profiler(filename=file_path)
            spacings, profiles_smoothed, peaks_lists, interval_indices = (
                profiler.get_spacings()
            )

            # Create and save image with measured areas
            fig, ax = profiler.annotate_image()
            fig.savefig(save_folder / f"{position}_image.jpg", dpi=300)
            plt.close()

            # Save spacings with respective interval-indices as .csv-file
            df = pd.DataFrame({"spacings": spacings, "interval": interval_indices})
            df.to_csv(save_folder / f"{position}_spacings.csv")

            # Save profile, smoothed profile, and peak positions as plot for each interval
            for profile_index, profile in enumerate(profiler.profiles):
                positions = profiler.positions[profile_index]
                profile_smooth = profiles_smoothed[profile_index]

                fig, ax = plt.subplots()
                ax.plot(positions, profile, zorder=0)
                ax.plot(positions, profile_smooth, zorder=1)
                peaks = peaks_lists[profile_index]
                ax.scatter(
                    [positions[i] for i in peaks],
                    [profile_smooth[i] for i in peaks],
                    color="red",
                    zorder=2,
                    s=4,
                )
                ax.set_xlabel("x-position [µm]")
                ax.set_ylabel("greyscale value")
                fig.savefig(
                    save_folder / f"{position}_profile{profile_index}.jpg", dpi=300
                )
                plt.close()

            # Append result
            mean, std = np.mean(spacings), np.std(spacings)
            spacing_res.append(mean)
            std_res.append(std)

        return spacing_res, std_res
