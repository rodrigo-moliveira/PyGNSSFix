"""Module with CSVData to store data from a CSV File"""
import numpy as np
import pandas as pd
import os


class CSVData:
    """
    CSVData class.

    A class to represent, store and manage data from a CSV file.

    This class provides methods to load, access, and manipulate data from CSV files, which can include
    position, velocity, timeseries measurements, or other types of numerical data.
    """

    def __init__(self, name, description, time_cols, data_cols, units=None, legend=None, title="", func_filter=None):
        """
        Initializes the CSVData object.

        Args:
            name(str): Short name of the dataset.
            description(str): Description of the dataset.
            time_cols(list[int]): List with the column indexes in the csv file containing the time information
            data_cols(list[int]): List with the column indexes in the csv file containing the data
            units(list[str] or None): optional. List of strings to specify the units of data. The dimension of the list
                must be consistent with the dimension of the `data_cols` list. Default is None.
            legend(list[str]): optional. List of strings to specify the legend of the data for plotting purposes
                This is the name of each axis in the plot. The dimension of the list must be consistent with the
                dimension of the `data_cols` list. Default is None.
            title(str): optional. Name of the title of the plot. Default is an empty string.
            func_filter(function or None): optional. Function to filter the data. Default is None.

        Raises:
            ValueError: an exception is raised if there are inconsistencies between the length of the arguments 'units',
                 'legend' and 'data_cols'.
        """
        self.name = name
        self.description = description
        self.title = title
        self.data = None
        self.data_cols = data_cols
        self.time_cols = time_cols
        self._dim = len(data_cols)  # dimension of the data array
        self.units = units
        self.legend = legend
        self.func_filter = func_filter

        if self.units and len(self.units) != self._dim:
            raise ValueError(f"Inconsistency between length of arguments 'units' {units} and 'data_cols' "
                             f"{self.data_cols}. They should have the same dimension")
        if self.legend and len(self.legend) != self._dim:
            raise ValueError(f"Inconsistency between length of arguments 'legend' {legend} and 'data_cols' "
                             f"{self.data_cols}. They should have the same dimension")

    def read_data(self, file):
        """
        Read data from the provided file. Currently, no unit conversion is performed.

        Args:
            file(pathlib.Path or str): path to the input CSV file
        Raises:
            ValueError : an exception is raised if an inconsistency between the shape of the input CSV data and the
                configured dimension of the data is verified
        """
        if not os.path.exists(file):
            raise ValueError(f"File path {file} does not exist")

        cols = list(self.time_cols) + list(self.data_cols)
        data = pd.read_csv(file, usecols=cols)
        if self.func_filter is not None:
            data = self.func_filter(data)

        if not isinstance(data, pd.DataFrame):
            raise ValueError(f"data should be a valid pandas DataFrame instance")

        n_epochs, n_dim = data.shape  # (n,m) shape, where n is the number of epochs and m is the row dimension

        # unpack shape
        n_dim -= len(self.time_cols)

        if self._dim != n_dim:
            raise ValueError(f"Inconsistency between the defined dimension of data (dim={self._dim}) and the shape "
                             f"of the input data {data.shape}. Please review the input CSV file")

        # Rename columns by index
        if self.legend:
            for i, new_name in zip(self.data_cols, self.legend):
                data.rename(columns={data.columns[i]: new_name}, inplace=True)

        self.data = data

    def __str__(self):
        return self.name

    def __repr__(self):
        return str(self.data.to_string())

    def is_empty(self) -> bool:
        """ Returns True if the dataset is empty """
        return self.data is None or len(self.data) == 0

    def to_data_array(self) -> pd.DataFrame:
        """ Returns a dataframe with the data columns only """
        data_matrix = self.data.iloc[:, list(self.data_cols)]
        return data_matrix

    def update_data_array(self, new_data: np.ndarray):
        """ Updates the data array with the new data """
        self.data.iloc[:, list(self.data_cols)] = new_data.copy()

    def to_time_array(self) -> pd.DataFrame:
        """ Returns a dataframe with the time columns only """
        time_matrix = self.data.iloc[:, list(self.time_cols)]
        return time_matrix

    def to_file(self):
        """
        Exports the internal DataFrame to a CSV-formatted string.

        Dynamically generates a header list that preserves the original time column names
        and appends the corresponding units in parentheses to the data column names.

        Returns:
            str: A CSV-formatted string representation of the data, stripped of trailing newlines.
        """
        header_list = list()
        for icol in self.time_cols:
            header_list.append(self.data.columns[icol])
        for iunit, icol in enumerate(self.data_cols):
            unit = self.units[iunit] if self.units else ""
            header_list.append(f"{self.data.columns[icol]}({unit})")
        return self.data.to_csv(path_or_buf=None, index=False, header=header_list).rstrip("\r\n")

    def init_data(self, time_array:np.ndarray, data_array:np.ndarray):
        """
        Initializes and validates the internal data structure from NumPy arrays.

        Horizontally stacks the time and data arrays, verifies that the number of data
        columns matches the expected dimension, and constructs a pandas DataFrame
        with appropriate column headers.

        Args:
            time_array (np.ndarray): 1D or 2D array of timestamps. Must be horizontally
                                     stackable with `data_array`.
            data_array (np.ndarray): 1D or 2D array of measurement data. The number of
                                     columns must match the expected dimension.

        Raises:
            ValueError: If the number of data columns does not match the expected
                        dimension defined in `self._dim`.
        """
        dataframe = np.hstack((time_array, data_array))

        n_epochs, n_dim = dataframe.shape  # (n,m) shape, where n is the number of epochs and m is the row dimension

        # unpack shape
        n_dim -= len(self.time_cols)

        if self._dim != n_dim:
            raise ValueError(f"Inconsistency between the defined dimension of data (dim={self._dim}) and the shape "
                             f"of the input data {dataframe.shape}. Please review.")

        self.data = pd.DataFrame(dataframe, columns=["time (sec)"] + self.legend)

    def get_data_for_epoch(self, time: list[float] | np.ndarray) -> np.ndarray | None:
        """Retrieve data corresponding to a given epoch.

        Matches the provided time values against the specified time columns.
        All time columns must match simultaneously.

        Args:
            time: Time values to match, with one value per time column.

        Returns:
            np.ndarray | None: Data values for the matching epoch, or None
                if no matching epoch is found.

        Raises:
            ValueError: If the number of time values differs from the number
                of time columns.
        """
        if isinstance(time, float):
            time = [time]

        if len(self.time_cols) != len(time):
            raise ValueError(
                "The number of time values must match the number of time columns."
            )

        # Build matching condition
        mask = np.ones(len(self.data), dtype=bool)

        for col, t in zip(self.time_cols, time):
            mask &= np.isclose(self.data.iloc[:, col], t, atol=1e-6)

        # Retrieve matching data
        matches = self.data.loc[mask]

        if matches.empty:
            return None

        return matches.iloc[0, self.data_cols].to_numpy()

    def find_intersect_times(self, other):
        """
        Find the time samples that are shared by both data objects.

        The time arrays of ``self`` and ``other`` are compared and the common
        time instants are identified. A time instant is considered a match if all
        of its time columns are equal between the two objects (row-wise equality).

        Args:
            other (src.data_mng.csv.csv_data.CSVData): The other data object whose
                time samples are to be matched against those of ``self``.

        Returns:
            tuple: A three-tuple ``(idx_this, idx_other, common_times)`` where

                - ``idx_this`` is the list of row indices into the time array of
                  ``self`` at which a common time occurs,
                - ``idx_other`` is the list of row indices into the time array of
                  ``other`` at which a common time occurs, and
                - ``common_times`` is the list of the shared time instants.

            The three lists are aligned, i.e. ``idx_this[k]``, ``idx_other[k]``,
            and ``common_times[k]`` all refer to the same shared time instant.

        Note:
            If a time instant appears more than once in ``self``, only the first
            occurrence is used. If there are no shared time samples, three empty
            lists are returned.
        """
        if len(self.time_cols) != len(other.time_cols):
            raise ValueError(f"The number of time columns must match between the two CSVData objects (got lengths {len(self.time_cols)} and {len(other.time_cols)}).")
        this_time = self.to_time_array().to_numpy()
        other_time = other.to_time_array().to_numpy()

        common_times = []
        idx_this = []
        idx_other = []

        for i, t1 in enumerate(other_time):
            matches = np.where(np.all(this_time == t1, axis=1))[0]

            if len(matches) > 0:
                common_times.append(t1)
                idx_other.append(i)
                idx_this.append(matches[0])

        return idx_this, idx_other, common_times