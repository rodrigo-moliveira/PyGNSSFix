import os

import numpy as np

from src.common_log import get_logger, INS_ALG_LOG
from src.io.config import config_dict, NumericalIntegrationMethod
from src.models.frames import quat_normalize
from src.models.frames.mechanization import ins_diff_eq
from src.utils.integrator import NumericalIntegrator


class INSPropagation:
    def __init__(self, trace_path, data_manager):
        """Initialise the sensor emulator from the global configuration.

        Reads the ``sensor_emulator`` section of *config_dict* to determine the
        attitude-differencing state, method, and finite-difference schemes, then
        sets up the required differentiators.  If the *algorithm* section requests
        trace-file output, a dedicated sub-directory is created under *trace_path*.

        Args:
            trace_path: Base directory under which sensor trace files will be
                stored
            data_manager: Instance responsible for reading/writing trace data.

        Raises:
            IOError: If the trace directory cannot be created.
            SensorEmulationError: If the attitude difference method is set to
                ``FIN_DEF`` but the attitude state is ``RPY``, which is an
                unsupported combination.

        """
        self.trace_dir = None
        self.data_manager = data_manager
        self.log = get_logger(INS_ALG_LOG)

        if config_dict.get("algorithm", "trace_files"):
            self.trace_dir = f"{trace_path}\\sensor_emulator"
            try:
                os.makedirs(self.trace_dir)
            except:
                raise IOError(f"Cannot create dir: {self.trace_dir}")

        # configuration from the user (available Euler, RK4, ...)
        self.method = NumericalIntegrationMethod.init_model(config_dict.get("integration", "method"))

        # Configure attitude form (propagate in euler, dcm, quat)


    def __str__(self):
        return "INS Propagation Algorithm"

    def find_integration_step(self,time):
        if self.method == NumericalIntegrationMethod.EULER:
            return time[1] - time[0]
        elif self.method == NumericalIntegrationMethod.RK4:
            return time[2] - time[0]
        else:
            raise NotImplementedError
        # return 0.0

    def compute(self):
        integrator = NumericalIntegrator(self.method, ins_diff_eq)

        # Get INS Measurements
        gyro = self.data_manager.get_data("gyro")
        accel = self.data_manager.get_data("accel")

        ins_time = np.array(gyro.to_time_array()).flatten()

        # based on integrator method, find the step
        step = round(self.find_integration_step(ins_time),4)
        stop_time = ins_time[-1] # TODO: change to config param

        # Get initial state
        init_pva = self.data_manager.get_data("init_pva")

        # Integrated state list
        state_list = [init_pva.copy()]

        # loop variables
        t = round(init_pva.time,4)
        state = state_list[0]
        while (t + step) < stop_time:
            next_t = round(t + step, 4)
            self.log.info(f"propagating state from time {t} to {next_t}.")

            new_state = integrator.compute(step, t, state, accel, gyro)
            new_state.time = next_t
            state_list.append(new_state.copy())
            new_state.attitude = quat_normalize(new_state.attitude)

            t = next_t
            state = new_state
            self.log.debug(f"propagated state {new_state}")

        # create and populate output vectors
        n = len(state_list)
        att_quat = np.zeros((n, 4))
        pos_lld = np.zeros((n, 3))
        vel_eb_n = np.zeros((n, 3))
        time_list = np.zeros((n, 1))
        for idx, state in enumerate(state_list):
            att_quat[idx, :] = state.attitude.copy()
            pos_lld[idx, :] = state.position.copy()
            vel_eb_n[idx, :] = state.velocity.copy()
            time_list[idx, 0] = state.time

        self.data_manager.est_pos.init_data(time_list, pos_lld)
        self.data_manager.est_vel_eb_n.init_data(time_list, vel_eb_n)
        self.data_manager.est_att_quat.init_data(time_list, att_quat)