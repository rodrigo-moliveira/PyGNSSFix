import os

import numpy as np

from src.common_log import get_logger, INS_ALG_LOG
from src.io.config import config_dict
from src.models.frames import quat2dcm, quat_normalize
from src.models.frames.mechanization import ins_diff_eq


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
        # for now just RK4

        # Configure attitude form (propagate in euler, dcm, quat)


    def __str__(self):
        return "INS Propagation Algorithm"

    def compute(self):
        # Get INS Measurements
        gyro = self.data_manager.get_data("gyro")
        accel = self.data_manager.get_data("accel")
        if (np.array(gyro.to_time_array()) != np.array(accel.to_time_array())).any():
            raise ValueError(f"Provided INS data (gyro and accel) must have the same time array.")
        time = np.array(gyro.to_time_array())
        n = len(time)

        # Get initial state
        init_pva = self.data_manager.get_data("init_pva")
        init_pos_lld = init_pva["pos_lld"]
        init_att_quat = init_pva["att_quat"] # from n to b
        init_vel_eb_n = init_pva["vel_eb_n"]
        c_nb0 = quat2dcm(init_att_quat) # from n to b

        # create output vectors
        att_quat = np.zeros((n, 4))
        pos_lld = np.zeros((n, 3))
        vel_eb_n = np.zeros((n, 3))  # NED vel
        vel_eb_b = np.zeros((n, 3))  # body vel
        # c_nb = [c_nb0]

        # initialize with initial condition at t0
        att_quat[0,:] = init_att_quat
        pos_lld[0,:] = init_pos_lld
        vel_eb_n[0,:] = init_vel_eb_n
        vel_eb_b[0,:] = c_nb0 @ init_vel_eb_n

        # For now Euler integration
        for i in range(1, len(time)):
            # get state at t_{i-1}
            att_quat_prev = att_quat[i - 1, :]
            v_eb_n_prev = vel_eb_n[i - 1, :]
            lld_prev = pos_lld[i - 1, :]
            w_ib_b_prev = np.array(gyro.data.iloc[i - 1, 1:4])
            f_ib_b_prev = np.array(accel.data.iloc[i - 1, 1:4])
            step = time[i] - time[i - 1]

            # implement x_dot = f(x,u)
            lld_dot, vel_dot, att_dot = ins_diff_eq(lld_prev, att_quat_prev, v_eb_n_prev, w_ib_b_prev, f_ib_b_prev)

            # Euler integration step from t_{i-1} to t_{i}
            pos_i = lld_prev + lld_dot * step
            vel_i = v_eb_n_prev + vel_dot * step
            quat_i = att_quat_prev + att_dot * step
            quat_i = quat_normalize(quat_i)

            # save results at index i
            vel_eb_n[i,:] = vel_i.copy()
            pos_lld[i,:] = pos_i.copy()
            att_quat[i,:] = quat_i.copy()

        self.data_manager.est_pos.init_data(time, pos_lld)
        self.data_manager.est_vel_eb_n.init_data(time, vel_eb_n)
        self.data_manager.est_att_quat.init_data(time, att_quat)
