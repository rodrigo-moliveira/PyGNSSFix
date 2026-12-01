""" INS Algorithm Manager Module """

import traceback

from src.io.config import config_dict, EnumAlgorithmINS
from src.errors import ConfigError
from src.common_log import MAIN_LOG, get_logger
from src.data_mng.ins.ins_data_mng import InsDataManager
from src.modules.ins.ins_propagation import INSPropagation
from src.modules.ins.sensor_emulator import SensorEmulator
from src.modules.performance.ins_performance_manager import INSPerformanceManager


class InsAlgorithmManager:
    """
    INS Algorithm Manager.

    This class executes the GNSS/INS solver algorithm. It is structured in the following tasks:
        * Constructs the :py:class:`InsDataManager` instance
        * Reads all the input data (:py:meth:`InsDataManager.read_inputs`)
        * Launches the configured INS algorithm, which can be:
            * Sensor Emulator
            * INS Strapdown Integration
            * INS Loosely Coupled

        Attributes:
            data_dir(str): absolute path where the output data is stored
            data_manager(InsDataManager): instance of the INS Data Manager
            main_log(logging.Logger): logger instance
    """

    def __init__(self, data_dir):
        # create data members
        self.data_manager = InsDataManager()
        self.main_log = None
        self.data_dir = data_dir

    def run(self):
        """ Main function that executes the INS Algorithm """
        self.main_log = get_logger(MAIN_LOG)
        self.main_log.info("Starting INS Algorithm Manager")
        ins_alg = config_dict.get('ins_alg')

        if ins_alg not in (EnumAlgorithmINS.SENSOR_EMULATOR, EnumAlgorithmINS.INS_INTEGRATION, EnumAlgorithmINS.LOOSELY_COUPLED):
            raise ConfigError(f"Selected Model {ins_alg} not valid. Available options are "
                              f"Sensor Emulator, INS Integration, Loosely Coupled")
        self.main_log.info(f"Running INS algorithm {ins_alg}")

        # Input Reader Module
        try:
            self.main_log.info(f"Starting Input Reader Module...")
            self.data_manager.read_inputs(ins_alg, f"{self.data_dir}\\trace")
        except Exception as e:
            self.main_log.error(f"Stopping execution of program due to error in execution of Input Reader Module: {e}")
            print(traceback.format_exc())
            exit(-1)

        # Main Algorithm Module
        try:
            self.main_log.info(f"Starting Main Algorithm Module...")
            self._compute(self.data_manager, ins_alg, f"{self.data_dir}\\trace")
        except Exception as e:
            self.main_log.error(f"Stopping execution of program due to error in execution of Main Algorithm "
                                f"Module: {e}")
            print(traceback.format_exc())
            exit(-1)

        # Output Writer Module
        try:
            self.main_log.info(f"Starting Output Writer Module...")
            self.data_manager.save_data(f"{self.data_dir}\\output")
        except Exception as e:
            self.main_log.error(f"Stopping execution of program due to error in execution of Output Writer Module: "
                                f"{str(e)}")
            print(traceback.format_exc())
            exit(-1)

        # Quality Manager Module
        try:
            self.main_log.info(f"Starting Quality Manager Module...")
            prf_mng = INSPerformanceManager(self.data_manager)
            prf_mng.process(self.data_dir)
            prf_mng.show_plots()
        except Exception as e:
            self.main_log.error(f"Stopping execution of program due to error in execution of Quality Manager Module: "
                                f"{str(e)}")
            print(traceback.format_exc())
            exit(-1)

        self.main_log.info(f"Successfully executed INS algorithm {ins_alg}")


    def _compute(self, data_manager, ins_alg, trace_path):
        """ Internal function for the computation of the INS solver task """

        if ins_alg == EnumAlgorithmINS.SENSOR_EMULATOR:
            # Running Sensor Emulator
            self.main_log.info(f"Running Sensor Emulator Module")
            alg = SensorEmulator(trace_path, data_manager)
            alg.compute()

        if ins_alg == EnumAlgorithmINS.INS_INTEGRATION:
            # Running INS Free Integration
            self.main_log.info(f"Running INS Free Integration Module")
            alg = INSPropagation(trace_path, data_manager)
            alg.compute()