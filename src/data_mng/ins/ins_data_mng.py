""" Data Manager for INS Algorithms
"""
import os

from src import WORKSPACE_PATH
from src.data_mng.csv.csv_data import CSVData
from src.data_mng.ins.ins_state_space import INSStateSpace
from src.data_mng.unit_conversions import convert_unit
from src.io.config import config_dict, EnumPositionForm, EnumAlgorithmINS, EnumVelocityFrame, EnumAttitudeForm
from src.io.config.import_imu import read_imu_file
from src.models.frames import *
from src.data_mng import Container
from src.common_log import IO_LOG, get_logger

__all__ = ["InsDataManager"]

from src.models.sensor.imu import IMU


class InsDataManager(Container):
    """Manage reference, navigation, and sensor data for an INS/GNSS run.

    Stores the data required for an Inertial Navigation System (INS) and
    Global Navigation Satellite System (GNSS) processing run. The class
    derives from :py:class:`Container` and organizes reference position,
    velocity, and attitude data; reference and measured IMU observations;
    GNSS data; and IMU sensor configuration.

    Most attributes are instances of :py:class:`CSVData`, which provide
    structured storage and metadata for time-tagged data. The ``gps`` and
    ``imu_sensor`` attributes hold their respective data or configuration
    objects.

    Attributes:
        ref_pos (CSVData): Reference geodetic position in latitude,
            longitude, and down coordinates (LLD). Columns represent
            latitude [rad], longitude [rad], and down [m].
        ref_pos_ecef (CSVData): Reference position in Earth-Centered,
            Earth-Fixed (ECEF) Cartesian coordinates.
        ref_vel_eb_n (CSVData): Reference velocity of the body with respect
            to the Earth, expressed in the local North-East-Down (NED) frame.
        ref_vel_eb_e (CSVData): Reference velocity of the body with respect
            to the Earth, expressed in the ECEF frame.
        ref_att_euler (CSVData): Reference attitude represented by Euler
            angles, using the navigation-to-body rotation convention, RPY_n^b.
        ref_att_quat (CSVData): Reference attitude represented by
            quaternions in scalar-last order [qx, qy, qz, qw], q_n^b.
        est_pos (CSVData): Estimated geodetic position in latitude,
            longitude, and down coordinates (LLD). Columns represent
            latitude [rad], longitude [rad], and down [m].
        est_pos_ecef (CSVData): Estimated position in Earth-Centered,
            Earth-Fixed (ECEF) Cartesian coordinates.
        est_vel_eb_n (CSVData): Estimated velocity of the body with respect
            to the Earth, expressed in the local North-East-Down (NED) frame.
        est_vel_eb_e (CSVData): Estimated velocity of the body with respect
            to the Earth, expressed in the ECEF frame.
        est_att_euler (CSVData): Estimated attitude represented by Euler
            angles, using the navigation-to-body rotation convention, RPY_n^b.
        est_att_quat (CSVData): Estimated attitude represented by
            quaternions in scalar-last order [qx, qy, qz, qw], q_n^b.
        true_gyro (CSVData): Reference angular-rate data from the gyroscope, w_ib^b.
        true_accel (CSVData): Reference acceleration data from the
            accelerometer, f_ib^b.
        gyro (CSVData): Gyroscope measurements or simulated observations.
        accel (CSVData): Accelerometer measurements or simulated observations.
        gps: GNSS data object with GNSS data-source configuration.
        imu_sensor: IMU sensor object with sensor configuration.
        init_pva (INSStateSpace) : initial PVA state for free integration or estimation
    """
    __slots__ = [
        "ref_pos",
        "ref_pos_ecef",
        "ref_vel_eb_n",
        "ref_vel_eb_e",
        "ref_att_euler",
        "ref_att_quat",
        "est_pos",
        "est_pos_ecef",
        "est_vel_eb_n",
        "est_vel_eb_e",
        "est_att_euler",
        "est_att_quat",
        "true_gyro",
        "true_accel",
        "gyro",
        "accel",
        "gps",
        "init_pva",
        "imu_sensor"]

    def __init__(self):
        """Initialize the data manager and its data containers.

        Calls the parent :py:class:`Container` constructor and initializes
        the attributes used to store reference navigation data, IMU data,
        GNSS data, and sensor configuration.
        """
        super().__init__()

        #################################
        #    Reference PVA Variables    #
        #################################

        self.ref_pos = CSVData(name="ref_pos",
            description="Reference position in the navigation (NED) frame, in LLD form",
            units=['rad', 'rad', 'm'],
            legend=['pos_lat', 'pos_lon', 'pos_down'],
            title="Position (LLD)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.ref_pos_ecef = CSVData(name="ref_pos_ecef",
            description="Reference position in the ECEF frame",
            units=['m', 'm', 'm'],
            legend=['pos_x', 'pos_y', 'pos_z'],
            title="Position (ECEF)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.ref_vel_eb_n = CSVData(name="ref_vel_eb^n",
            description="Reference velocity in the navigation frame (NED)",
            units=['m/s', 'm/s', 'm/s'],
            legend=['vel_n', 'vel_e', 'vel_d'],
            title="Velocity v_eb^n (NED)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.ref_vel_eb_e = CSVData(name="ref_vel_eb^e",
            description="Reference velocity in the Earth Fixed Frame (ECEF)",
            units=['m/s', 'm/s', 'm/s'],
            legend=['vel_x', 'vel_y', 'vel_z'],
            title="Velocity v_eb^e (ECEF)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.ref_att_euler = CSVData(name="ref_att_euler",
            description="Reference attitude (Euler angles, ZYX convention) from navigation n to body frame b",
            units=['rad', 'rad', 'rad'],
            legend=['ref_roll', 'ref_pitch', 'ref_yaw'],
            title="Attitude (Euler Angles)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.ref_att_quat = CSVData(name="ref_att_quat",
             description="Reference attitude quaternion (scalar first, Q0 convention) from navigation n to body frame b, q_n^b",
             units=['', '', '', ''],
             legend=['q0', 'q1', 'q2', 'q3'],
             title="Attitude quaternion q_n^b",
             time_cols=[0],
             data_cols=[1, 2, 3, 4])

        #################################
        #    Reference PVA Variables    #
        #################################

        self.est_pos = CSVData(name="est_pos",
            description="Estimated position in the navigation (NED) frame, in LLD form",
            units=['rad', 'rad', 'm'],
            legend=['pos_lat', 'pos_lon', 'pos_down'],
            title="Position (LLD)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.est_pos_ecef = CSVData(name="est_pos_ecef",
            description="Estimated position in the ECEF frame",
            units=['m', 'm', 'm'],
            legend=['pos_x', 'pos_y', 'pos_z'],
            title="Position (ECEF)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.est_vel_eb_n = CSVData(name="est_vel_eb^n",
            description="Estimated velocity in the navigation frame (NED)",
            units=['m/s', 'm/s', 'm/s'],
            legend=['vel_n', 'vel_e', 'vel_d'],
            title="Velocity v_eb^n (NED)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.est_vel_eb_e = CSVData(name="est_vel_eb^e",
            description="Estimated velocity in the Earth Fixed Frame (ECEF)",
            units=['m/s', 'm/s', 'm/s'],
            legend=['vel_x', 'vel_y', 'vel_z'],
            title="Velocity v_eb^e (ECEF)",
            time_cols=[0],
            data_cols=[1, 2, 3])

        self.est_att_euler = CSVData(name="est_att_euler",
             description="Estimated attitude (Euler angles, ZYX convention) from navigation n to body frame b",
             units=['rad', 'rad', 'rad'],
             legend=['ref_roll', 'ref_pitch', 'ref_yaw'],
             title="Attitude (Euler Angles)",
             time_cols=[0],
             data_cols=[1, 2, 3])

        self.est_att_quat = CSVData(name="est_att_quat",
            description="Estimated attitude quaternion (scalar first, Q0 convention) from navigation n to body frame b, q_n^b",
            units=['', '', '', ''],
            legend=['q0', 'q1', 'q2', 'q3'],
            title="Attitude quaternion q_n^b",
            time_cols=[0],
            data_cols=[1, 2, 3, 4])

        #######################
        # Sensor Measurements #
        #######################

        # True (errorless) gyro readout measurements
        self.true_gyro = CSVData(name='true_gyro',
            description='true angular velocity in the body frame (w_ib_b)',
            units=['rad/s', 'rad/s', 'rad/s'],
            legend=['gyro_x', 'gyro_y', 'gyro_z'],
            title="Gyroscope True w_ib_b",
            time_cols=[0],
            data_cols=[1, 2, 3])

        # True (errorless) accelerometer readout measurements
        self.true_accel = CSVData(name='true_accel',
            description='true acceleration in the body frame (f_ib_b)',
            units=['m/s^2', 'm/s^2', 'm/s^2'],
            legend=['accel_x', 'accel_y', 'accel_z'],
            title="Accelerometer True f_ib_b",
            time_cols=[0],
            data_cols=[1, 2, 3])

        # Real (with error) gyro readout measurements
        self.gyro = CSVData(name='gyro',
            description='gyro measurements w_ib_b',
            units=['rad/s', 'rad/s', 'rad/s'],
            legend=['gyro_x', 'gyro_y', 'gyro_z'],
            title="Gyroscope Readouts w_ib_b",
            time_cols=[0],
            data_cols=[1, 2, 3])

        # Real (with error) accelerometer readout measurements
        self.accel = CSVData(name='accel',
             description='accelerometer measurements f_ib_b',
             units=['m/s^2', 'm/s^2', 'm/s^2'],
             legend=['accel_x', 'accel_y', 'accel_z'],
             title="Accelerometer Readouts f_ib_b",
             time_cols=[0],
             data_cols=[1, 2, 3])

        # Sensors
        self.imu_sensor = IMU()
        self.gps = None
        self.init_pva = None

    def __str__(self):
        return f'{type(self).__name__}( DataManager for INS algorithms )'

    def __repr__(self):
        return str(self)

    def add_data(self, data_name, data):
        """
        Adds the provided data to this DataManager instance.

        Args:
            data_name(str): the string name of the data to fill, matching one of the class attributes
            data(Any): data object to be stored

        Raises:
            AttributeError: an `AttributeError` is raised if the `data_name` string does not match one of the
                class attributes
        """
        if data_name in self.__slots__:
            setattr(self, data_name, data)
        else:
            raise AttributeError(f"Unsupported data: {data_name}, not in {self.__slots__}")

    def get_data(self, data_name):
        """
        Args:
            data_name(str): the data to be fetched
        Returns:
            Any: returns the queried data for the provided `data_name` attribute
        """
        # single data
        if isinstance(data_name, str):
            if data_name in self.__slots__:
                return getattr(self, data_name)
            else:
                raise AttributeError(f'{data_name} is not available.')
        return None

    def _read_input_pva(self):
        """ Reads input Position, Velocity and Attitude data and fills the corresponding attributes """
        log = get_logger(IO_LOG)

        # Import Position Data
        file_ref_pos = config_dict.get("inputs", "reference_position", "file")
        pos_form = EnumPositionForm.init_model(config_dict.get("inputs", "reference_position", "form"))
        pos_units = config_dict.get("inputs", "reference_position", "units")

        log.info(f"reading position data stored in file {file_ref_pos} (pos_form={pos_form})...")

        # transform LLA or ECEF forms to LLD
        if pos_form == EnumPositionForm.POS_LLA or pos_form == EnumPositionForm.POS_LLD:
            # Input Position provided in LLA Form
            self.ref_pos.read_data(f"{WORKSPACE_PATH}/{file_ref_pos}")
            time = np.array(self.ref_pos.to_time_array())
            self.ref_pos_ecef.init_data(time, np.zeros((len(time), 3)))

            if pos_form == EnumPositionForm.POS_LLA:
                pos_lla = convert_unit(self.ref_pos.to_data_array(), pos_units, self.ref_pos.units)
                pos_lld = base_convertion(pos_lla, sc_lla2lld)
            else:
                pos_lld = convert_unit(self.ref_pos.to_data_array(), pos_units, self.ref_pos.units)
            pos_ecef = base_convertion(pos_lld, sc_lld2ecef)

        elif pos_form == EnumPositionForm.POS_ECEF:
            # Input Position provided in ECEF Form
            self.ref_pos_ecef.read_data(f"{WORKSPACE_PATH}/{file_ref_pos}")
            time = np.array(self.ref_pos_ecef.to_time_array())
            self.ref_pos.init_data(time, np.zeros((len(time), 3)))

            pos_ecef = convert_unit(self.ref_pos_ecef.to_data_array(), pos_units, self.ref_pos_ecef.units)
            pos_lld = base_convertion(pos_ecef, sc_ecef2lld)

        else:
            raise AttributeError(f"Position form is not valid. Should be one of "
                                 f"{EnumPositionForm.show_options()}.")
        self.ref_pos.update_data_array(pos_lld)
        self.ref_pos_ecef.update_data_array(pos_ecef)

        # Import Attitude Data
        file_ref_att = config_dict.get("inputs", "reference_attitude", "file")
        att_form = EnumAttitudeForm.init_model(config_dict.get("inputs", "reference_attitude", "form"))
        att_units = config_dict.get("inputs", "reference_attitude", "units")

        log.info(f"reading attitude data stored in file {file_ref_att} (pos_form={att_form})...")

        if att_form == EnumAttitudeForm.RPY:
            self.ref_att_euler.read_data(f"{WORKSPACE_PATH}/{file_ref_att}")
            time = np.array(self.ref_att_euler.to_time_array())
            self.ref_att_quat.init_data(time, np.zeros((len(time), 4)))
            att_euler = convert_unit(self.ref_att_euler.to_data_array(), att_units, self.ref_att_euler.units)
            att_quat = base_convertion(att_euler, sc_euler2quat)
        elif att_form == EnumAttitudeForm.QUAT:
            self.ref_att_quat.read_data(f"{WORKSPACE_PATH}/{file_ref_att}")
            time = np.array(self.ref_att_quat.to_time_array())
            self.ref_att_euler.init_data(time, np.zeros((len(time), 3)))
            att_quat = np.array(self.ref_att_quat.to_data_array())
            att_euler = base_convertion(att_quat, sc_quat2euler)
        else:
            raise AttributeError(
                f"Input attitude form is currently not available. Only forms available are RPY and QUAT.")

        self.ref_att_euler.update_data_array(att_euler)
        self.ref_att_quat.update_data_array(att_quat)

        # Import Velocity Data
        file_ref_vel = config_dict.get("inputs", "reference_velocity", "file")
        vel_frame = EnumVelocityFrame.init_model(config_dict.get("inputs", "reference_velocity", "frame"))
        vel_units = config_dict.get("inputs", "reference_velocity", "units")
        log.info(f"reading data '{self.ref_vel_eb_n.name}' stored in file {file_ref_vel}...")

        if vel_frame == EnumVelocityFrame.FRAME_N:
            self.ref_vel_eb_n.read_data(f"{WORKSPACE_PATH}/{file_ref_vel}")
            time = np.array(self.ref_vel_eb_n.to_time_array())
            self.ref_vel_eb_e.init_data(time, np.zeros((len(time), 3)))

            vel_eb_n = convert_unit(self.ref_vel_eb_n.to_data_array(), vel_units, self.ref_vel_eb_n.units)
            vel_eb_e = base_convertion(vel_eb_n, sc_vel_n2e, np.array(self.ref_pos.to_data_array()))

        elif vel_frame == EnumVelocityFrame.FRAME_E:
            self.ref_vel_eb_e.read_data(f"{WORKSPACE_PATH}/{file_ref_vel}")
            time = np.array(self.ref_vel_eb_e.to_time_array())
            self.ref_vel_eb_n.init_data(time, np.zeros((len(time), 3)))

            vel_eb_e = convert_unit(self.ref_vel_eb_e.to_data_array(), vel_units, self.ref_vel_eb_e.units)
            vel_eb_n = base_convertion(vel_eb_e, sc_vel_e2n, np.array(self.ref_pos.to_data_array()))
        else:
            raise AttributeError(
                f"Velocity frame is currently not available. Only navigation frame N and E is available.")
        self.ref_vel_eb_n.update_data_array(vel_eb_n)
        self.ref_vel_eb_e.update_data_array(vel_eb_e)


    def _read_input_ins(self):
        """ Reads gyroscope and accelerometer measurement data and fills the corresponding attributes """
        log = get_logger(IO_LOG)

        # Import Gyroscope data
        file_gyro = config_dict.get("inputs", "imu", "gyroscope_file")
        log.info(f"reading gyroscope data stored in file {file_gyro}...")
        self.gyro.read_data(f"{WORKSPACE_PATH}/{file_gyro}")
        time_gyro = np.array(self.gyro.to_time_array()).flatten()

        # Import Accelerometer data
        file_accel = config_dict.get("inputs", "imu", "accelerometer_file")
        log.info(f"reading accelerometer data stored in file {file_accel}...")
        self.accel.read_data(f"{WORKSPACE_PATH}/{file_accel}")
        time_accel = np.array(self.accel.to_time_array()).flatten()

        if (time_accel != time_gyro).any():
            raise ValueError(f"Provided INS data (gyro and accel) must have the same time array.")

        # Import and validate initial time
        time = float(config_dict.get("initial_state", "initial_time"))
        if len(np.where(time_gyro == time)) != 1:
            raise AttributeError(f"Initial time {time} not available in the gyroscope database, or available multiple times.")
        if len(np.where(time_accel == time)) != 1:
            raise AttributeError(f"Initial time {time} not available in the accelerometer database, or available multiple times.")

        # Import initial position
        init_pos_data = config_dict.get("initial_state", "initial_position", "data")
        pos_form = EnumPositionForm.init_model(config_dict.get("initial_state", "initial_position", "form"))
        pos_units = config_dict.get("initial_state", "initial_position", "units")

        log.info(f"Reading initial position data {init_pos_data}, pos_form={pos_form}...")

        if pos_form == EnumPositionForm.POS_LLA:
            pos_lla = convert_unit(np.array(init_pos_data), pos_units, self.est_pos.units)
            pos_lld = base_convertion(pos_lla, sc_lla2lld)
        elif pos_form == EnumPositionForm.POS_LLD:
            pos_lld = convert_unit(np.array(init_pos_data), pos_units, self.est_pos.units)
        elif pos_form == EnumPositionForm.POS_ECEF:
            pos_ecef = convert_unit(np.array(init_pos_data), pos_units, self.est_pos_ecef.units)
            pos_lld = base_convertion(pos_ecef, sc_ecef2lld)
        else:
            raise AttributeError(f"Position form is not valid. Should be one of "
                                 f"{EnumPositionForm.show_options()}.")

        # Import initial attitude
        init_att_data = config_dict.get("initial_state", "initial_attitude", "data")
        att_form = EnumAttitudeForm.init_model(config_dict.get("initial_state", "initial_attitude", "form"))
        att_units = config_dict.get("initial_state", "initial_attitude", "units")

        log.info(f"Reading initial attitude data {init_att_data}, att_form={att_form}...")

        if att_form == EnumAttitudeForm.RPY:
            att = convert_unit(np.array(init_att_data), att_units, self.est_att_euler.units)
            # q_n_b = base_convertion(att_euler, sc_euler2quat)
        elif att_form == EnumAttitudeForm.QUAT:
            att = np.array(init_att_data)
        else:
            raise AttributeError(
                f"Input attitude form is currently not available. Only forms available are RPY and QUAT.")

        # Import initial velocity
        init_vel_data = config_dict.get("initial_state", "initial_velocity", "data")
        vel_frame = EnumVelocityFrame.init_model(config_dict.get("initial_state", "initial_velocity", "frame"))
        vel_units = config_dict.get("initial_state", "initial_velocity", "units")

        log.info(f"Reading initial velocity data {init_vel_data}, vel_frame={vel_frame}...")

        if vel_frame == EnumVelocityFrame.FRAME_N:
            vel_eb_n = convert_unit(np.array(init_vel_data), vel_units, self.est_vel_eb_n.units)
        elif vel_frame == EnumVelocityFrame.FRAME_E:
            vel_eb_e = convert_unit(np.array(init_vel_data), vel_units, self.est_vel_eb_e.units)
            vel_eb_n = base_convertion(vel_eb_e, sc_vel_e2n, pos_lld)
        else:
            raise AttributeError(
                f"Velocity frame is currently not available. Only navigation frame N and E is available.")
        self.init_pva = INSStateSpace(time, pos_lld, vel_eb_n, att, att_form)

    def read_inputs(self, ins_alg: EnumAlgorithmINS, trace_dir):
        """
        Function to read the input data. The data files are read from the user configurations
        according to the chosen algorithm.
        There are mandatory inputs for each INS Algorithm.

        Args:
            ins_alg(EnumAlgorithmINS): INS Algorithm Enumeration
            trace_dir(str): path to write trace files
        Raises:
            IOError: an exception is raised if the trace directory is not created successfully
        """
        log = get_logger(IO_LOG)

        if ins_alg == EnumAlgorithmINS.SENSOR_EMULATOR:
            log.info(f"Reading Sensor Emulator Inputs.")

            # Input Reference PVA data
            log.info("Reading reference PVAT data")
            self._read_input_pva()

            # Sensor (IMU/GNSS) configuration
            imu_path = config_dict.get("inputs", "imu_sensor_file")
            read_imu_file(f"{WORKSPACE_PATH}/{imu_path}", self.imu_sensor, log=log)
            # Add GNSS file here

        elif ins_alg == EnumAlgorithmINS.INS_INTEGRATION:
            log.info(f"Reading INS Free Integration Inputs.")

            # Read INS measurements
            log.info("Reading input INS data (IMU and initial PVAT state)")
            self._read_input_ins()

            # Input Reference PVA data (for comparison / performance manager)
            if config_dict.get("inputs", "read_reference_data") is True:
                log.info("Reading reference PVAT data")
                self._read_input_pva()
            else:
                log.info("Skip reading reference PVAT data due to user configuration")

        else:
            raise IOError(f"Unknown Model {ins_alg}")

        if config_dict.get("inputs", "trace_files"):
            self._trace_files(trace_dir)

    def _trace_files(self, trace_dir):
        inputs_dir = f"{trace_dir}\\inputs"
        try:
            os.makedirs(inputs_dir)
        except:
            raise IOError(f"Cannot create dir: {inputs_dir}")

        # trace data files
        if not self.ref_pos.is_empty():
            with open(f"{inputs_dir}\\ReferencePositionLLD.txt", "w", newline="") as file:
                file.write(self.ref_pos.to_file())

        if not self.ref_pos_ecef.is_empty():
            with open(f"{inputs_dir}\\ReferencePositionECEF.txt", "w", newline="") as file:
                file.write(self.ref_pos_ecef.to_file())

        if not self.ref_vel_eb_n.is_empty():
            with open(f"{inputs_dir}\\ReferenceVelocityNED.txt", "w", newline="") as file:
                file.write(self.ref_vel_eb_n.to_file())

        if not self.ref_vel_eb_e.is_empty():
            with open(f"{inputs_dir}\\ReferenceVelocityECEF.txt", "w", newline="") as file:
                file.write(self.ref_vel_eb_e.to_file())

        if not self.ref_att_euler.is_empty():
            with open(f"{inputs_dir}\\ReferenceAttitudeEuler.txt", "w", newline="") as file:
                file.write(self.ref_att_euler.to_file())

        if not self.ref_att_quat.is_empty():
            with open(f"{inputs_dir}\\ReferenceAttitudeQuat.txt", "w", newline="") as file:
                file.write(self.ref_att_quat.to_file())

    def save_data(self, directory):
        log = get_logger(IO_LOG)

        for attribute in self.__slots__:
            data = getattr(self, attribute, None)

            if isinstance(data, CSVData):
                if not data.is_empty():
                    if "ref" in data.name:
                        # Skip (input) reference data (these should go to trace files)
                        continue
                    log.info(f"Saving data {data.name} to {directory}")
                    with open(f"{directory}\\{data.name}.txt", "w", newline="") as file:
                        file.write(data.to_file())