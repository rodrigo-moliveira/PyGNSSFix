""" Definition of some useful python Enumeration objects """

from enum import Enum
from src.errors import EnumError


class EnumSolver(Enum):
    """ Enumeration for the type of solver (Least-Squares or Weighted Least-Squares) """
    LS = 0
    WLS = 1
    EKF = 2

    @classmethod
    def show_options(cls):
        return f"[ LS, WSL, EKF ]"

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "wls":
            return EnumSolver.WLS
        elif model_str.lower() == "ls":
            return EnumSolver.LS
        elif model_str.lower() == "ekf":
            return EnumSolver.EKF
        else:
            raise EnumError(f"Unsupported Solver Model {model_str}. Available options are {cls.show_options()}")


class EnumAlgorithmPNT(Enum):
    """ Enumeration for the GNSS PNT algorithm (SPS, PR_PPP) """
    SPS = 0
    PR_PPP = 1
    CP_PPP = 2
    DGNSS = 3

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "sps":
            return EnumAlgorithmPNT.SPS
        elif model_str.lower() == "dgnss":
            return EnumAlgorithmPNT.DGNSS
        elif model_str.lower() == "pr-ppp":
            return EnumAlgorithmPNT.PR_PPP
        elif model_str.lower() == "cp-ppp":
            return EnumAlgorithmPNT.CP_PPP
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'SPS', 'DGNSS', 'PR-PPP', 'CP-PPP'"


class EnumAlgorithmINS(Enum):
    """ Enumeration for the INS algorithm (Sensor Emulator, INS Integration, Loosely Coupled) """
    SENSOR_EMULATOR = 0
    INS_INTEGRATION = 1
    LOOSELY_COUPLED = 2

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "sensor emulator":
            return EnumAlgorithmINS.SENSOR_EMULATOR
        elif model_str.lower() == "ins integration":
            return EnumAlgorithmINS.INS_INTEGRATION
        elif model_str.lower() == "loosely coupled":
            return EnumAlgorithmINS.LOOSELY_COUPLED
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'Sensor Emulator', 'INS Integration', 'Loosely Coupled'"


class EnumObservationModel(Enum):
    """
    Enumeration for the selected GNSS Observation model. Available models are:
        * uncombined model (single or dual frequency)
        * combined (iono-free combination)
    """
    UNCOMBINED = 0
    COMBINED = 1

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "uncombined":
            return EnumObservationModel.UNCOMBINED
        elif model_str.lower() == "combined":
            return EnumObservationModel.COMBINED
        else:
            raise EnumError(f"Unsupported observation model {model_str}. Available options are 'uncombined', "
                            f"'combined'")

    @classmethod
    def show_options(cls):
        return f"[0 - Uncombined Model (Single or Dual Frequency), 1 - Combined (Iono-Free Combination)]"


class EnumOnOff(Enum):
    """ Enumeration for the activation or deactivation of models (Disabled or Enabled) """
    DISABLED = 0
    ENABLED = 1

    @classmethod
    def show_options(cls):
        return f"[0 - DISABLED, 1 - ENABLED]"


class EnumFrequencyModel(Enum):
    """ Enumeration for the Frequency Model to be implemented in the estimation process (single or dual frequency) """
    SINGLE_FREQ = 0
    DUAL_FREQ = 1

    @classmethod
    def show_options(cls):
        return f"[ SINGLE_FREQ, DUAL_FREQ]"

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "single":
            return EnumFrequencyModel.SINGLE_FREQ
        elif model_str.lower() == "dual":
            return EnumFrequencyModel.DUAL_FREQ
        else:
            raise EnumError(f"Unsupported Frequency Model {model_str}. Available options are {cls.show_options()}")


class EnumIonoModel(Enum):
    """ Enumeration for the Ionosphere A-priori Model (Disabled, Klobuchar, NTCM-G or IONEX) """
    DISABLED = 0
    KLOBUCHAR = 1
    NTCMG = 2
    IONEX = 3

    @classmethod
    def show_options(cls):
        return f"[ NONE, Klobuchar, NTCM-G, IONEX]"

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "none":
            return EnumIonoModel.DISABLED
        elif model_str.lower() == "klobuchar":
            return EnumIonoModel.KLOBUCHAR
        elif model_str.lower() == "ntcm-g" or model_str.lower() == "ntcmg":
            return EnumIonoModel.NTCMG
        elif model_str.lower() == "ionex":
            return EnumIonoModel.IONEX
        else:
            raise EnumError(f"Unsupported Ionospheric Model {model_str}. Available options are {cls.show_options()}")


class EnumTropoModel(Enum):
    """ Enumeration for the Troposphere A-priori Model (Disabled, Saastamoinen, GPT3) """
    DISABLED = 0
    SAASTAMOINEM = 1
    GPT3 = 2

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "none":
            return EnumTropoModel.DISABLED
        elif model_str.lower() == "saastamoinen":
            return EnumTropoModel.SAASTAMOINEM
        elif model_str.lower() == "gpt3":
            return EnumTropoModel.GPT3
        else:
            raise EnumError(f"Unsupported Tropospheric Model {model_str}. Available options are {cls.show_options()}")

    @classmethod
    def show_options(cls):
        return f"[ NONE, Saastamoinen, GPT3]"


class EnumTropoMap(Enum):
    """ Enumeration for the Troposphere Map function (Saastamoinen, GMF, VMF1, VMF3) """
    SAASTAMOINEM = 0
    GMF = 1
    VMF1 = 2
    VMF3 = 3

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "saastamoinen":
            return EnumTropoMap.SAASTAMOINEM
        elif model_str.lower() == "gmf":
            return EnumTropoMap.GMF
        elif model_str.lower() == "vmf1":
            return EnumTropoMap.VMF1
        elif model_str.lower() == "vmf3":
            return EnumTropoMap.VMF3
        else:
            raise EnumError(f"Unsupported Tropospheric Map Function {model_str}. "
                            f"Available options are {cls.show_options()}")

    @classmethod
    def show_options(cls):
        return f"[ Saastamoinen, GMF, VMF1, VMF3]"


class EnumTransmissionTime(Enum):
    """ Enumeration for the Computation of Transmission Time model (Geometric, Pseudorange, NAPEOS) """
    GEOMETRIC = 0
    PSEUDORANGE = 1
    NAPEOS = 2

    @classmethod
    def show_options(cls):
        return f"[0 - GEOMETRIC, 1 - PSEUDORANGE, 2 - NAPEOS]"


class EnumSatelliteBias(Enum):
    """
    Enumeration for the selected Satellite Bias type. The available types are:
        * broadcast code biases (BGD for GAL and TGD for GPS)
        * precise DCBs (differential code bias)
        * precise OSBs (observation specific bias)
    """
    BROADCAST = 0
    DCB = 1
    OSB = 2

    @classmethod
    def show_options(cls):
        return f"[0 - BGD/TGD, 1 - DCB, 2 - OSB]"


class EnumPCVModel(Enum):
    """
    Enumeration for the Phase Center Variation (PCV) Model:
        * 0: non-azimuth dependent
        * 1: azimuth dependent
    """
    NON_AZI_DEPENDENT = 0
    AZI_DEPENDENT = 1

    @classmethod
    def show_options(cls):
        return f"[0 - non-azimuth dependent, 1 - azimuth dependent]"


class EnumLambdaMethod(Enum):
    """
    Enumeration for the Lambda Method used in the ambiguity resolution.

    Available methods are:
        1 - Integer Least Squares (ILS)
        2 - Integer Rounding (IR)
        3 - Integer bootstrapping (BS)
        4 - Partial ambiguity resolution (PAR)
        5 - ILS + Ratio Test
    """
    ILS = 1
    IR = 2
    BS = 3
    PAR = 4
    ILS_RATIO_TEST = 5

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "ils":
            return EnumLambdaMethod.ILS
        elif model_str.lower() == "ir":
            return EnumLambdaMethod.IR
        elif model_str.lower() == "bs":
            return EnumLambdaMethod.BS
        elif model_str.lower() == "par":
            return EnumLambdaMethod.PAR
        elif model_str.lower() == "ils + ratio test":
            return EnumLambdaMethod.ILS_RATIO_TEST
        else:
            raise EnumError(f"Unsupported Lambda Method {model_str}. Available options are {cls.show_options()}")

    @classmethod
    def show_options(cls):
        return f"[ILS, IR, BS, PAR, ILS + Ratio Test]"


class EnumNoiseProcess(Enum):
    """
    Enumeration for the process noise models.

    Available process noise models are:
        1 - Random Constant
        2 - White Noise
        3 - Random Walk
        4 - Gauss-Markov
    """
    RANDOM_CONSTANT = 1
    WHITE_NOISE = 2
    RANDOM_WALK = 3
    GAUSS_MARKOV = 4
    CONSTANT = 5

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "random_constant":
            return EnumNoiseProcess.RANDOM_CONSTANT
        elif model_str.lower() == "white_noise":
            return EnumNoiseProcess.WHITE_NOISE
        elif model_str.lower() == "random_walk":
            return EnumNoiseProcess.RANDOM_WALK
        elif model_str.lower() == "gauss_markov":
            return EnumNoiseProcess.GAUSS_MARKOV
        elif model_str.lower() == "constant":
            return EnumNoiseProcess.CONSTANT
        else:
            raise EnumError(f"Unsupported Process Noise Model {model_str}. Available options are {cls.show_options()}")

    @classmethod
    def show_options(cls):
        return f"[random_constant, constant, white_noise, random_walk, gauss_markov]"

class EnumPositionForm(Enum):
    """ Enumeration for the Position Form """
    POS_LLA = 0
    POS_LLD = 1
    POS_ECEF = 2

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "lla":
            return EnumPositionForm.POS_LLA
        elif model_str.lower() == "lld":
            return EnumPositionForm.POS_LLD
        elif model_str.lower() == "ecef":
            return EnumPositionForm.POS_ECEF
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'LLA', 'LLD', 'ECEF'"

class EnumVelocityFrame(Enum):
    """ Enumeration for the Velocity Frame """
    FRAME_N = 0
    FRAME_B = 1
    FRAME_E = 2

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "n":
            return EnumVelocityFrame.FRAME_N
        elif model_str.lower() == "b":
            return EnumVelocityFrame.FRAME_B
        elif model_str.lower() == "e":
            return EnumVelocityFrame.FRAME_E
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'N', 'B', 'E'"

class EnumAttitudeForm(Enum):
    """ Enumeration for the Attitude Form """
    RPY = 0
    QUAT = 1
    DCM = 2

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "rpy":
            return EnumAttitudeForm.RPY
        elif model_str.lower() == "quat":
            return EnumAttitudeForm.QUAT
        elif model_str.lower() == "dcm":
            return EnumAttitudeForm.DCM
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'RPY', 'QUAT', 'DCM'"


class EnumAttitudeDiffState(Enum):
    """ Enumeration for the Attitude Form to perform differentiation for sensor emulator """
    RPY = 0
    QUAT = 1
    DCM = 2

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "rpy":
            return EnumAttitudeDiffState.RPY
        elif model_str.lower() == "quat":
            return EnumAttitudeDiffState.QUAT
        elif model_str.lower() == "dcm":
            return EnumAttitudeDiffState.DCM
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'RPY', 'QUAT', 'DCM'"


class EnumAttitudeDiffMethod(Enum):
    """ Enumeration for the Attitude method to perform differentiation for sensor emulator """
    FIN_DEF = 0
    REL_ATT = 1

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "finite-difference":
            return EnumAttitudeDiffMethod.FIN_DEF
        elif model_str.lower() == "relative-attitude":
            return EnumAttitudeDiffMethod.REL_ATT
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'finite-difference', 'relative-attitude'"

class EnumFinDiffMethod(Enum):
    """ Enumeration for the finite-difference algorithm for sensor emulator """
    F2P = 0 # forward-two-point
    C2P = 1 # central-two-point
    F3P = 2 # forward-three-point
    B3P = 3 # backward-three-point
    C5P = 4 # central-five-point
    OPT = 5 # optimal

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "forward-two-point":
            return EnumFinDiffMethod.F2P
        elif model_str.lower() == "central-two-point":
            return EnumFinDiffMethod.C2P
        elif model_str.lower() == "forward-three-point":
            return EnumFinDiffMethod.F3P
        elif model_str.lower() == "backward-three-point":
            return EnumFinDiffMethod.B3P
        elif model_str.lower() == "central-five-point":
            return EnumFinDiffMethod.C5P
        elif model_str.lower() == "optimal":
            return EnumFinDiffMethod.OPT
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'forward-two-point', 'central-two-point', 'forward-three-point', 'backward-three-point', 'central-five-point', 'optimal'"

class NumericalIntegrationMethod(Enum):
    """ Enumeration for the numerical integration algorithm """
    EULER = 0
    RK4 = 1

    @classmethod
    def init_model(cls, model_str: str):
        if model_str.lower() == "euler":
            return NumericalIntegrationMethod.EULER
        elif model_str.lower() == "rk4":
            return NumericalIntegrationMethod.RK4
        else:
            raise EnumError(f"Unsupported algorithm {model_str}. Available options are {cls.show_options()}.")

    @classmethod
    def show_options(cls):
        return f"'euler', 'rk4'"