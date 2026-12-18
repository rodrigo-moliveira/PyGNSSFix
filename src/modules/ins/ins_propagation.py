""" Module with algorithm for INS Propagation (free integration) """
import os
import numpy as np

from src.common_log import get_logger, INS_ALG_LOG
from src.data_mng.ins.ins_state_space import INSStateSpace, INSStateSpaceExtended
from src.io.config import config_dict, NumericalIntegrationMethod, EnumAttitudeForm
from src.models.frames import base_convertion, sc_vel_n2e, sc_lld2ecef
from src.models.frames.mechanization import ins_diff_eq, ins_state_stm_function
from src.utils.integrator import NumericalIntegrator


class INSPropagation:
    def __init__(self, trace_path, data_manager):
        """Initialise the INS propagation algorithm from the global configuration.

        Reads the ``integration`` section of *config_dict* to determine the
        numerical integration method, attitude form, and step configuration.
        If the *algorithm* section requests trace-file output, a dedicated
        sub-directory is created under *trace_path* for storing INS propagation
        trace files.

        Args:
            trace_path: Base directory under which INS propagation trace files
                will be stored.
            data_manager: Instance responsible for reading/writing trace data.

        Raises:
            IOError: If the trace directory cannot be created.
        """
        self.trace_dir = None
        self.data_manager = data_manager
        self.log = get_logger(INS_ALG_LOG)

        if config_dict.get("algorithm", "trace_files"):
            self.trace_dir = f"{trace_path}\\ins_propagation"
            try:
                os.makedirs(self.trace_dir)
            except:
                raise IOError(f"Cannot create dir: {self.trace_dir}")

        # configurations from the user
        self.method = NumericalIntegrationMethod.init_model(config_dict.get("integration", "method"))
        self.att_form = EnumAttitudeForm.init_model(config_dict.get("integration", "attitude_form"))
        self.step_config = config_dict.get("integration", "step")
        self.compute_stm = config_dict.get("integration", "compute_STM")

    def __str__(self):
        return "INS Propagation Algorithm"

    @staticmethod
    def round_time(time):
        return round(time, 4)

    def find_integration_step(self, imu_time):
        """
        Determine the integration step size for the INS propagation.

        If ``self.step_config`` is set to -1, the step is automatically derived
        from the IMU time samples:

        - Euler method: the step is the time difference between the first two
          samples, i.e. imu_time[1] - imu_time[0].
        - RK4 method: the step is the time span of the first three samples,
          i.e. imu_time[2] - imu_time[0].

        Otherwise, the user-specified value ``self.step_config`` is used directly.
        The resulting step is validated before being returned.

        Args:
            imu_time (numpy.ndarray): The IMU measurement time vector from which
                the step is derived when automatic detection is enabled
                (step_config == -1).

        Returns:
            float: The integration step size (in seconds).

        Raises:
            NotImplementedError: If automatic step detection is enabled
                (step_config == -1) but the integration method is neither Euler
                nor RK4.
        """
        if self.step_config == -1:
            if self.method == NumericalIntegrationMethod.EULER:
                step = imu_time[1] - imu_time[0]
            elif self.method == NumericalIntegrationMethod.RK4:
                step = imu_time[2] - imu_time[0]
            else:
                raise NotImplementedError
        else:
            step = self.step_config
        step = self.round_time(step)
        self._validate_integration_step(imu_time, step)
        return step

    def _validate_integration_step(self, imu_time, step):
        """
        Validate that the fixed integration step is compatible with the IMU
        sampling for the current integration method.

        The integration is fixed-step, so the step must align with the IMU time
        grid:

        - Euler: step must be a positive integer multiple of the IMU sampling
          interval (dt_imu). I.e. step = k * dt_imu with k >= 1.
        - RK4: step must be a positive *even* integer multiple of dt_imu, i.e.
          step = 2k * dt_imu with k >= 1. This ensures the RK4 midpoint
          (t + step/2) coincides with an available IMU sample.

        Args:
            imu_time (numpy.ndarray): The IMU measurement time vector (uniformly
                sampled) from which the sampling interval is derived.
            step (float): The fixed integration step size to validate.

        Raises:
            ValueError: If the step is non-positive, the IMU time vector is
                insufficient, the IMU sampling interval is non-positive, the step
                is not an integer multiple of the IMU interval, or (for RK4) the
                multiple is odd.
            NotImplementedError: If the current integration method is neither
                Euler nor RK4.
        """
        if step <= 0:
            raise ValueError(f"Integration step must be positive, got {step}")

        if len(imu_time) < 2:
            raise ValueError("imu_time must contain at least 2 samples to determine the IMU sampling interval")

        dt_imu = self.round_time(imu_time[1] - imu_time[0])
        if dt_imu <= 0:
            raise ValueError(f"IMU sampling interval must be positive, got {dt_imu}")

        ratio = step / dt_imu
        if not np.isclose(ratio, np.round(ratio), atol=1e-9):
            raise ValueError(
                f"Integration step ({step}) is not an integer multiple of the "
                f"IMU sampling interval ({dt_imu}). Ratio = {ratio:.6f}"
            )

        k = int(np.round(ratio))

        if self.method == NumericalIntegrationMethod.EULER:
            if k < 1:
                raise ValueError(
                    f"Integration step ({step}) is smaller than the IMU "
                    f"sampling interval ({dt_imu}). At least 1 IMU sample per step is required."
                )

        elif self.method == NumericalIntegrationMethod.RK4:
            if k < 2:
                raise ValueError(
                    f"Integration step ({step}) is too small for RK4. At least "
                    f"2 IMU intervals ({2 * dt_imu}) are required per step."
                )
            if k % 2 != 0:
                raise ValueError(
                    f"Integration step ({step}) is an odd multiple (k={k}) of the "
                    f"IMU sampling interval ({dt_imu}). RK4 requires an even multiple "
                    f"so that the midpoint (t + step/2) coincides with an available "
                    f"IMU sample. Next valid step: {(k + 1) * dt_imu}"
                )

        else:
            raise NotImplementedError(f"Step validation not implemented for method {self.method}")

    def _store_outputs(self, state_list):
        """
        Store the propagated INS states into the data manager output objects.

        Iterates over the list of propagated states and converts each into the
        required output representations:

        - Position: latitude-longitude-down (LLD) and ECEF.
        - Velocity: in the n-frame (v_eb_n) and in the ECEF frame (v_eb_e).
        - Attitude: as a quaternion (scalar-last, [qx, qy, qz, qw]) and as
          roll-pitch-yaw Euler angles.
        - Time: extracted from each state.
        - Optionally writes the propagated STM to a trace file.

        All converted arrays are then registered with the corresponding
        ``data_manager`` output objects via their ``init_data`` method.

        Args:
            state_list (list[INSStateSpace | INSStateSpaceExtended]): The list of propagated INS states
                to be stored. Each element must be an INSStateSpace/INSStateSpaceExtended instance
                holding the position (LLD), velocity (v_eb_n), attitude, and
                time for one time step.
        """
        n = len(state_list)
        att_quat = np.zeros((n, 4))
        att_euler = np.zeros((n, 3))
        pos_lld = np.zeros((n, 3))
        pos_ecef = np.zeros((n, 3))
        vel_eb_n = np.zeros((n, 3))
        vel_eb_e = np.zeros((n, 3))
        time_list = np.zeros((n, 1))

        if isinstance(state_list[0], INSStateSpaceExtended) and self.trace_dir is not None:
            fh = open(f"{self.trace_dir}/StateTransitionMatrix.txt","w")
        else:
            fh = None

        for idx, state in enumerate(state_list):
            # Position
            pos_lld[idx, :] = state.position.copy()
            pos_ecef[idx, :] = base_convertion(pos_lld[idx, :], sc_lld2ecef)

            # Velocity
            vel_eb_n[idx, :] = state.velocity.copy()
            vel_eb_e[idx, :] = base_convertion(vel_eb_n[idx, :], sc_vel_n2e, np.array([pos_lld[idx, :]]))

            # Attitude
            att_quat[idx, :] = state.return_attitude_form(EnumAttitudeForm.QUAT)
            att_euler[idx, :] = state.return_attitude_form(EnumAttitudeForm.RPY)

            # Time
            time_list[idx, 0] = state.time

            if fh is not None:
                fh.write(f"{state.time}\n{np.array2string(state.stm,max_line_width=1000)}\n\n\n")

        # Create all data_manager outputs
        self.data_manager.est_pos.init_data(time_list, pos_lld)
        self.data_manager.est_pos_ecef.init_data(time_list, pos_ecef)
        self.data_manager.est_vel_eb_n.init_data(time_list, vel_eb_n)
        self.data_manager.est_vel_eb_e.init_data(time_list, vel_eb_e)
        self.data_manager.est_att_quat.init_data(time_list, att_quat)
        self.data_manager.est_att_euler.init_data(time_list, att_euler)

        if fh is not None:
            fh.close()

    def compute(self):
        """ Main function for the INSPropagation algorithm to execute. """
        if self.compute_stm is True:
            integrator = NumericalIntegrator(self.method, ins_state_stm_function)
        else:
            integrator = NumericalIntegrator(self.method, ins_diff_eq)

        # Get IMU Measurements
        gyro = self.data_manager.get_data("gyro")
        accel = self.data_manager.get_data("accel")

        imu_time = np.array(gyro.to_time_array()).flatten()

        # based on integrator method, find the step
        step = self.find_integration_step(imu_time)
        self.log.info(f"Integration step size: {step}")

        stop_time = config_dict.get("integration", "last_integration_epoch")
        if stop_time == -1:
            stop_time = imu_time[-1]
        self.log.info(f"Final propagation time: {stop_time}")

        # Get initial state
        init_pva = self.data_manager.get_data("init_pva")
        self.log.info(f"Initial State: {str(init_pva)}")

        state = init_pva.copy()
        state.change_attitude_form(self.att_form)

        # Integrated state list
        if self.compute_stm is True:
            state_extended = INSStateSpaceExtended(state, np.eye(10))
            state_list = [state_extended]
        else:
            state_list = [state]

        # loop variables
        t = init_pva.time
        state = state_list[0]
        next_t = t + step

        while next_t < stop_time:
            self.log.info(f"propagating state from time {t} to {next_t}.")

            new_state = integrator.compute(step, t, state, accel, gyro)
            new_state.time = next_t
            new_state.normalize_attitude()
            state_list.append(new_state.copy())

            # Next iteration variables
            t = next_t
            next_t = self.round_time(t + step)
            state = new_state
            self.log.debug(f"propagated state {new_state}")

        # create and populate output vectors
        self._store_outputs(state_list)
