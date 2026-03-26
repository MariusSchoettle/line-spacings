import os


class DataLoaderConc:
    '''
    Loads microscopy data from concentration and pumping-rate screening.
    
    Input:
        Directory that includes subdirectories from different experimental conditions.
        Inside each subdirectory microscopy images are saved as .jpg
        The filename should contain the pumprate as "2.0mlh", "2.5mlh", etc. in between underscores.
    
    Properties:
        concentrations: List of names given by subdirectory filenames.
        sample_names: hierarchical, json-style datastructure:
            {concentration1: {pumprate1: [filename1, ...], ...}, ...}

            datatypes:
                concentrations and filenames: string
                pumprates: float
    '''
    def __init__(self, data_directory):
        self.data_directory = data_directory
        self.sample_names = {}

        self.concentrations = []
        for sub_directory in os.listdir(data_directory):
            self.concentrations.append(sub_directory)
            data_path = f"{data_directory}/{sub_directory}"

            rate2files = {}
            for filename in os.listdir(data_path):
                rate_temp = self.rate_from_filename(filename)
                if rate_temp not in rate2files.keys():
                    rate2files.update({rate_temp: [filename]})
                else:
                    rate2files[rate_temp].append(filename)
            
            self.sample_names.update({sub_directory: rate2files})

    def rate_from_filename(self, filename):
        rate_sep = filename.split("_")
        for i in rate_sep:
            if i[-3:] == "mlh":
                return float(i[:-3])

class DataLoaderPos:
    '''
    Loads microscopy data from position screening.
    
    Input:
        Directory that includes microscopy images saved as .jpg
        The filename should contain the position as "1pos", "2pos", etc, in between underscores.
    
    Properties:
        sample_names: dict
            {position1:  filename1, position2: filename2, ...}

            datatypes:
                filename: string
                position: int
    '''
    def __init__(self, data_directory):
        self.data_directory = data_directory
        self.sample_names = {}

        for filename in os.listdir(data_directory):
            pos_temp = self.pos_from_filename(filename)
            self.sample_names.update({pos_temp: filename})

    def pos_from_filename(self, filename):
        pos_sep = filename.split("_")
        for i in pos_sep:
            if i[-3:] == "pos":
                return int(i[:-3])
