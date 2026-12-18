""" Utility functions for the mechanization equations of the INS """


import numpy as np

from src.constants import EARTH_ROTATION
from src.data_mng.ins.ins_state_space import INSStateSpace, INSStateSpaceExtended
from src.io.config import EnumAttitudeForm
from src.models.frames import frames, quat_multiply, quat_inverse
from src.utils.math_utils import vector2skew_symmetric, skew_symmetric2vector

w_ie_e = np.array([0, 0, EARTH_ROTATION])  # in rad/s. This vector is also w_ie_i, although this is not needed

# Methods to compute angular velocities
def compute_w_en_n(v_eb_n, lld):
    """Compute the transport rate w_en^n (rotation of NED frame with respect
    to EARTH frame in navigation frame coordinates).

    As the vehicle travels over the curved Earth, the local North-East-Down
    (NED) frame changes orientation relative to the Earth-fixed (ECEF) frame.
    This function computes that angular rate, commonly called the *transport
    rate*, from the vehicle's NED velocity and its geodetic position.

    The three components (expressed in N, E, D axes) are:

    .. math::

        \\omega_N = \\frac{v_E}{R_n^*}

        \\omega_E = -\\frac{v_N}{R_m^*}

        \\omega_D = -\\frac{v_E \\tan\\varphi}{R_n^*}

    where

    * \\(R_m^* = R_m - d\\) and \\(R_n^* = R_n - d\\) are the *effective*
      radii of curvature (see :func:`get_earth_radii`), accounting for the
      vehicle's altitude (note that *d* is positive in the down direction)
    * \\(\\varphi\\) is the geodetic latitude in radians.

    Args:
        v_eb_n (numpy.ndarray): Velocity of the body with respect to the ECEF frame,
            expressed in NED axes, shape ``(3,)`` in m/s.
            Order: ``[v_N, v_E, v_D]``.
        lld (numpy.ndarray) : Geodetic position, shape ``(3,)``:
            ``[lat (rad), lon (rad), down (m)]``.

    Returns:
        tuple : ``(w_en_n, rm_effective, rn_effective)``:

        * ``w_en_n`` – Transport rate w_en^n, shape ``(3,)`` in rad/s,
          expressed in NED axes: ``[w_N, w_E, w_D]``.
        * ``rm_effective`` – Effective meridian radius of curvature
          (Rm − d), in metres.
        * ``rn_effective`` – Effective prime-vertical radius of curvature
          (Rn − d), in metres.
    """
    v_n, v_e, _ = v_eb_n[:]
    lat, _, d = lld[:]

    rm, rn = frames.get_earth_radii(lat)

    rm_effective = rm - d
    rn_effective = rn - d

    w_en_n = np.zeros(3)

    w_en_n[0] = v_e / rn_effective  # wN
    w_en_n[1] = -v_n / rm_effective  # wE
    w_en_n[2] = -v_e * np.tan(lat) / rn_effective  # wD

    return w_en_n, rm_effective, rn_effective


def compute_w_ie_e():
    """Return the Earth's rotation rate vector expressed in the ECEF frame,
    that is the rotation of the e frame with respect to i frame, in e frame
    coordinates.

    Returns:
        numpy.ndarray: of shape ``(3,)`` in rad/s – the constant vector
        ``[0, 0, EARTH_ROTATION]``.
    """
    return w_ie_e


def compute_w_ie_n(lat):
    """Project the Earth rotation rate into the local NED frame.

    Rotates the constant ECEF Earth-rate vector
    ``[0, 0, w_ie]`` into the North-East-Down frame at the given geodetic
    latitude:

    Args:
        lat (float): Geodetic latitude in **radians**.

    Returns:
        numpy.ndarray: array of shape ``(3,)`` in rad/s – Earth rotation rate
        expressed in NED axes: ``[w_N, w_E, w_D]``.
    """
    return np.array([np.cos(lat),
                     0,
                     -np.sin(lat)]) * EARTH_ROTATION


def compute_w_nb_b_euler(euler_dot, euler):
    """Compute the body angular rate w_nb^b from Euler-angle rates,
    that is, implements the attitude kinematics equation in Euler-angle
    state space.

    Converts the time-derivative of the 3-2-1 (yaw-pitch-roll / Z-Y-X
    intrinsic) Euler angles into the corresponding body-frame angular
    velocity vector using the standard kinematic relationship:

        w_x = phi_dot - psi_dot * np.sin(theta)
        w_y = theta_dot * cos_phi + psi_dot * cos_theta * sin_phi
        w_z = psi_dot * cos_phi * cos_theta - theta_dot * sin_phi

    Args:
        euler_dot (numpy.ndarray): Time derivative of the Euler angles, shape ``(3,)`` in
            rad/s.  Order: ``[φ̇ (roll rate), θ̇ (pitch rate), ψ̇ (yaw rate)]``.
        euler (numpy.ndarray): Current Euler angles, shape ``(3,)`` in radians.
            Order: ``[φ (roll), θ (pitch), ψ (yaw)]``.

    Returns:
        numpy.ndarray : array of shape ``(3,)`` in rad/s – angular velocity of
        the body frame with respect to the navigation frame, expressed in
        body axes: ``[w_x^b, w_y^b, w_z^b]``.

    Note:
        This formulation is singular at θ = ±90° (gimbal lock), just as
        the Euler-angle parameterization itself.
    """

    phi_dot, theta_dot, psi_dot = euler_dot[:]
    phi, theta, psi = euler[:]

    sin_phi = np.sin(phi)
    cos_phi = np.cos(phi)
    cos_theta = np.cos(theta)

    w_nb_b = np.zeros(3)

    w_nb_b[0] = phi_dot - psi_dot * np.sin(theta)
    w_nb_b[1] = theta_dot * cos_phi + psi_dot * cos_theta * sin_phi
    w_nb_b[2] = psi_dot * cos_phi * cos_theta - theta_dot * sin_phi

    return w_nb_b

def compute_w_nb_b_dcm(dcm_dot, dcm_n_b):
    """Compute the body angular rate w_nb^b from the DCM and its derivative,
    that is, implements the attitude kinematics equation in DCM
    state space.

    Uses the kinematic DCM equation

        d(C_n^b)/dt = C_n^b * Skew_bn^b

    and solves for the angular-rate vector by inverting the skew operation:

        Skew_nb^b = -d(C_n^b)/dt * (C_n^b)^T

    Args:
        dcm_dot (numpy.ndarray): Time derivative of the direction-cosine matrix C_n^b
            (navigation-to-body), shape ``(3, 3)``.
        dcm_n_b (numpy.ndarray): Current direction-cosine matrix C_n^b, shape ``(3, 3)``.

    Returns:
        (numpy.ndarray) : array of shape ``(3,)`` in rad/s – angular velocity of
        the body frame with respect to the navigation frame, expressed in
        body axes.

    Note:
        The result is extracted from the skew-symmetric matrix via
        :func:`skew_symmetric2vector`, which reads the three independent
        off-diagonal elements.
    """
    skew_nb_b = -dcm_dot @ dcm_n_b.T
    w_nb_b = skew_symmetric2vector(skew_nb_b)

    return w_nb_b

def compute_w_nb_b_quat(quat_dot, q_n_b):
    """Compute the body angular rate w_nb^b from the quaternion and its derivative,
    that is, implements the attitude kinematics equation in quaternion
    state space.

    Uses the kinematic quaternion equation

        q_dot = 1/2 * w_nb^b ⊗ q_n^b

    and isolates the rate vector:

        w_nb^b = 2 * q_dot ⊗ q_n^b^{-1}

    The scalar (fourth) component of the resulting quaternion product is
    zero by construction and is discarded.

    Args:
        quat_dot (numpy.ndarray): Time derivative of the unit quaternion q_n^b, shape
            ``(4,)``.  Convention: scalar last, that is ``[x, y, z, w]``
        q_n_b (numpy.ndarray): Current unit quaternion q_n^b, shape ``(4,)``

    Returns:
        numpy.ndarray : array of shape ``(3,)`` in rad/s – angular velocity of
        the body frame with respect to the navigation frame, expressed in
        body axes.

    """
    w = 2.0 * quat_multiply(quat_dot, quat_inverse(q_n_b))
    w_nb_b = w[0:3]
    return w_nb_b

###############################################
# N-Frame Mechanization Equations (Emulation) #
###############################################

def compute_w_ib_b(c_nb, w_ie_n, w_en_n, w_nb_b):
    """Compute the ideal (true) gyroscope readout via N-frame mechanization.

    The gyroscope measures the total angular rate of the body frame (b)
    with respect to the inertial frame (i), expressed in body axes:

        w_ib^b = C_nb^b (w_ie^n + w_en^n) + w_nb^b

    where the chain of frames is **I → E → N → B**:

    * ``w_ie^n`` – Earth rotation rate expressed in the NED frame
      (see :func:`compute_w_ie_n`).
    * ``w_en^n`` – Transport rate due to vehicle motion over the curved
      Earth surface (see :func:`compute_w_en_n`).
    * ``w_nb^b`` – Body angular rate with respect to the NED frame
      (see :func:`compute_w_nb_b_euler` / ``_dcm`` / ``_quat``).
    * ``C_n^b`` – Direction-cosine matrix from NED to body axes.

    Args:
        c_nb (numpy.ndarray): DCM from navigation (NED) to body frame, shape ``(3, 3)``.
        w_ie_n (numpy.ndarray): Earth rotation rate in NED axes, shape ``(3,)`` in rad/s.
        w_en_n (numpy.ndarray): Transport (NED-frame) rate due to vehicle motion,
            shape ``(3,)`` in rad/s.
        w_nb_b (numpy.ndarray): Body angular rate with respect to the NED frame,
            expressed in body axes, shape ``(3,)`` in rad/s.

    Returns:
        numpy.ndarray: array of shape ``(3,)`` in rad/s – the ideal gyroscope
        readout (specific angular rate of b wrt i, expressed in b).
    """
    # w_ib^b = C_nb^b (w_ie^n + w_en^n) + w_nb^b
    return c_nb @ w_ie_n + c_nb @ w_en_n + w_nb_b


def compute_f_ib_b(c_nb, c_en, w_en_n, w_ie_n, v_eb_n_dot, g_eb_e, v_eb_n):
    """Compute the ideal (true) accelerometer readout via N-frame mechanization.
    -> explain that g is gravity with respect to E and not I
    The accelerometer measures the specific force (non-gravitational
    acceleration) of the body with respect to the inertial frame, expressed
    in body axes.  In the NED frame the equation of motion gives:

        f_ib_b = c_nb * (v_eb_n_dot - c_en @ g_eb_e + (skew_en_n + 2 * skew_ie_n) @ v_eb_n)

    and the body-frame readout is obtained by projecting into the body
    axes:

    where

    * ``d(v_eb^n)/dt`` – time derivative of the body velocity in the NED frame
      (computed from the reference trajectory - differentiation).
    * ``g_eb^e`` – local gravity vector, that is, the gravity of the body with
        respect to the ECEF frame (Coriolis effect must be removed from inertial gravity)
    * ``w_en^n x v`` – transport-rate Coriolis term (curvature of the
      local-level frame).
    * ``2 w_ie^n x v`` – Earth-rotation Coriolis term.

    Args:
        c_nb: DCM from navigation (NED) to body frame, shape ``(3, 3)``.
        c_en: DCM from ECEF to NED frame, shape ``(3, 3)``.
        w_en_n: Transport rate in NED axes, shape ``(3,)`` in rad/s.
        w_ie_n: Earth rotation rate in NED axes, shape ``(3,)`` in rad/s.
        v_eb_n_dot: Time derivative of the ECEF velocity expressed in NED,
            shape ``(3,)`` in m/s².
        g_eb_e: local gravity vector in ECEF axes,
            shape ``(3,)`` in m/s².
        v_eb_n: Velocity of the body with respect to ECEF, expressed in
            NED axes, shape ``(3,)`` in m/s.

    Returns:
        np.ndarray : array of shape ``(3,)`` in m/s² – the ideal accelerometer
        readout (specific force of b wrt i, expressed in b).
    """
    # accelerometer readout
    skew_en_n = vector2skew_symmetric(w_en_n)
    skew_ie_n = vector2skew_symmetric(w_ie_n)
    f_ib_n = v_eb_n_dot - c_en @ g_eb_e + (skew_en_n + 2 * skew_ie_n) @ v_eb_n
    f_ib_b = c_nb @ f_ib_n  # accelerometer readout
    return f_ib_b

def compute_imu_readouts(lld, w_nb_b, v_eb_n, v_eb_n_dot, c_nb):
    """Compute ideal (error-free) IMU readouts via N-frame mechanization.

        Given the vehicle's geodetic position, attitude, and velocity state,
        this function evaluates the full N-frame mechanization equations to
        produce the gyroscopic angular rate and the specific-force (accelerometer)
        readout that a perfect IMU would observe.

        Pipeline
        --------
        1. **Frame geometry** – Build the ECEF→NED rotation matrix ``C_en``
           from the current latitude/longitude and compute the local gravity
           vector at the vehicle's ECEF position.
        2. **Angular rates** – Evaluate the Earth-rotation rate in NED
           (w_ie^n), the transport rate from vehicle motion (w_en^n), and
           accept the body rate w_nb^b as input.
        3. **Mechanization** – Combine the rates and velocities through
           :func:`compute_w_ib_b` and :func:`compute_f_ib_b` to obtain the
           body-frame readouts.

        Args:
            lld (np.ndarray): Geodetic position, shape ``(3,)``:
                ``[lat (rad), lon (rad), down (m)]``.
                **Convention:** altitude is *positive downwards* (i.e. depth
                below the ellipsoid).  For an aircraft or satellite above the
                ellipsoid, pass ``alt`` as a **negative** value.
            w_nb_b (np.ndarray): Body angular rate with respect to the navigation frame,
                expressed in body axes, shape ``(3,)`` in rad/s.
            v_eb_n (np.ndarray): Velocity of the body with respect to ECEF, expressed in
                NED axes, shape ``(3,)`` in m/s.  Order:
                ``[v_N, v_E, v_D]``.
            v_eb_n_dot (np.ndarray): Time derivative of *v_eb_n*, shape ``(3,)`` in m/s².
            c_nb (np.ndarray): DCM from NED to body frame, shape ``(3, 3)``.

        Returns:
            tuple [np.ndarray,np.ndarray] : A tuple ``(w_ib_b, f_ib_b)``:
            * ``w_ib_b`` – Ideal gyroscope readout (specific angular rate of
              B wrt I, in body axes), shape ``(3,)`` in rad/s.
            * ``f_ib_b`` – Ideal accelerometer readout (specific force of
              B wrt I, in body axes), shape ``(3,)`` in m/s².
        """
    # Get rotation vectors between frames i-e, e-n and n-b, and local gravity vector
    c_en = frames.latlon2dcm_e_ned(lld[0], lld[1])  # matrix from e to n
    w_ie_n = compute_w_ie_n(lld[0])
    w_en_n, _, _ = compute_w_en_n(v_eb_n, lld)
    r_eb_e = np.array(
        frames.geodetic2cartesian(lld[0], lld[1], -lld[2]))  # remember that altitude is positive downwards!
    g_eb_e = frames.grav_acceleration(r_eb_e, mode="earth")

    # Apply the mechanization equations (in the n-frame)
    w_ib_b = compute_w_ib_b(c_nb, w_ie_n, w_en_n, w_nb_b)
    f_ib_b = compute_f_ib_b(c_nb, c_en, w_en_n, w_ie_n, v_eb_n_dot, g_eb_e, v_eb_n)

    return w_ib_b, f_ib_b

#################################################
# N-Frame Mechanization Equations (Integration) #
#################################################
def ins_diff_eq(time, ins_state, accel_db, gyro_db):
    """
    Compute the n-frame INS mechanization (time derivative) of the INS state.

    This function evaluates the inertial navigation kinematics equations of motion
    for the navigation (n-) frame representation, i.e. it returns the time
    derivative of the current INSStateSpace (the position, velocity and attitude).
    It combines the current state with the inertial measurements (specific force
    and gyro rate) to mechanize the navigation solution forward in time.

    The following n-frame quantities are computed internally and used to form
    the derivatives:

    - Earth rotation rate w_ie_n.
    - Transport rate w_en_n (with the corresponding effective Earth radii) and
      geodetic position in the Earth-centered frame.
    - Gravity vector expressed in the n-frame g_n.
    - The navigation-to-body DCM C_nb and the body-to-navigation rate w_nb_b.

    Args:
        time: The time instant at which the state derivatives are to be
            evaluated. Must match a valid measurement epoch in both
            accel_db and gyro_db.
        ins_state (INSStateSpace): The current n-frame INS state whose
            derivatives are to be computed.
        accel_db (CSVData): Data object from which the specific force f_ib_b is
            retrieved via get_data_for_epoch().
        gyro_db (CSVData): Data object from which the body-frame angular rate w_ib_b is
            retrieved via get_data_for_epoch().

    Returns:
        INSStateSpace: A new state at the same time whose components are the
            time derivatives of the input state: position derivative (in LLD
            units), velocity derivative v_eb_n_dot, and attitude derivative
            (in the same attitude form as ins_state).

    Raises:
        ValueError: If a gyro or accelerometer measurement for ``time`` cannot
            be found.
    """

    # fetch state and INS measurements
    lld = ins_state.position # lat, long, down
    v_eb_n = ins_state.velocity # velocity in n frame
    att_n_b = ins_state.attitude # from n to b
    att_form = ins_state.attitude_form
    w_ib_b = gyro_db.get_data_for_epoch(time)
    f_ib_b = accel_db.get_data_for_epoch(time)

    if w_ib_b is None:
        raise ValueError(f"Could not find gyro measurement for time {time}")
    if f_ib_b is None:
        raise ValueError(f"Could not find accel measurement for time {time}")

    # get intermediate vectors
    w_ie_n = compute_w_ie_n(lld[0])
    w_en_n, rm_effective, rn_effective = compute_w_en_n(v_eb_n, lld)
    r_eb_e = np.array(
        frames.geodetic2cartesian(lld[0], lld[1], -lld[2]))  # remember that altitude is positive downwards!
    g_eb_e = frames.grav_acceleration(r_eb_e, mode="earth")
    c_en = frames.latlon2dcm_e_ned(lld[0], lld[1])  # matrix from e to n
    c_nb = ins_state.return_attitude_form(EnumAttitudeForm.DCM) # dcm from n to b
    w_nb_b = w_ib_b - c_nb @ (w_en_n + w_ie_n)

    # attitude dot
    att_dot = attitude_dot(att_n_b, w_nb_b, att_form=att_form)

    # velocity dot
    vel_dot = velocity_dot(w_en_n, w_ie_n, c_nb.T, f_ib_b, c_en @ g_eb_e, v_eb_n)

    # position dot
    lld_dot = position_dot(lld, v_eb_n, rm_effective, rn_effective)
    return INSStateSpace(time, lld_dot, vel_dot, att_dot, att_form)

def attitude_dot(att, w_nb_b, att_form):
    """
    Compute the time derivative of the attitude for a given representation.

    Given the current attitude and the body-frame navigation-to-body rate
    w_nb_b, the corresponding time derivative of the attitude is computed.
    The exact formula depends on att_form:

    - RPY: Euler angle kinematic equations for roll-pitch-yaw:
        roll_dot  = (w_nb^b[1] * sin(roll) + w_nb^b[2] * cos(roll)) * tan(pitch) + w_nb^b[0]
        pitch_dot = w_nb^b[1] * cos(roll) - w_nb^b[2] * sin(roll)
        yaw_dot   = (w_nb^b[1] * sin(roll) + w_nb^b[2] * cos(roll)) / cos(pitch)

        where w_nb^b has the x,y,z components (w_nb^b[0], w_nb^b[1], w_nb^b[2])

    - DCM: The kinematics DCM equation is used:
        d(C_n^b)/dt = -Skew(w_nb^b) @ C_n^b

    - QUAT: The kinematics quaternion equation is used:
        d(q_n^b)/dt = 1/2 * w_nb^b ⊗ q_n^b

    where Skew(v) is the 3x3 skew-symmetric cross-product matrix of vector v.

    Args:
        att (numpy.ndarray): The current attitude. Shape depends on
            att_form: 3-element Euler angle vector for RPY, 3x3 DCM for
            DCM, or 4-element quaternion for QUAT.
        w_nb_b (numpy.ndarray): The body-frame navigation-to-body angular
            rate w_nb_b (3 elements).
        att_form (EnumAttitudeForm): The attitude representation (RPY, DCM, or
            QUAT) that att uses.

    Returns:
        numpy.ndarray: The time derivative of the attitude in the same form as
            att.

    Raises:
        ValueError: If att_form is not one of RPY, DCM, or QUAT.
    """
    if att_form == EnumAttitudeForm.RPY:
        phi, theta, psi = att[:]

        phi_dot = (w_nb_b[1] * np.sin(phi) + w_nb_b[2] * np.cos(phi)) * np.tan(theta) + w_nb_b[0]
        theta_dot = w_nb_b[1] * np.cos(phi) - w_nb_b[2] * np.sin(phi)
        psi_dot = (w_nb_b[1] * np.sin(phi) + w_nb_b[2] * np.cos(phi)) / np.cos(theta)

        att_dot = np.array([phi_dot, theta_dot, psi_dot])

    elif att_form == EnumAttitudeForm.DCM:
        # d(C_n^b)/dt = -Skew_nb^b * C_n^b
        c_nb = att
        skew_nb_b = vector2skew_symmetric(w_nb_b)
        dcm_dot = -skew_nb_b @ c_nb

        att_dot = dcm_dot

    elif att_form == EnumAttitudeForm.QUAT:
        # q_dot = 1/2 * w_nb^b ⊗ q_n^b
        q_n_b = att
        w_nb_b_quat = np.array([w_nb_b[0], w_nb_b[1], w_nb_b[2], 0.0])
        q_dot = 0.5 * quat_multiply(w_nb_b_quat, q_n_b)

        att_dot = q_dot

    else:
        raise ValueError(f"Attitude form {att_form} is not supported.")

    return att_dot



def velocity_dot(w_en_n, w_ie_n, c_bn, f_ib_b, g_n, v_eb_n):
    """
    Compute the n-frame velocity time derivative (velocity mechanization).

    Evaluates the n-frame velocity differential equation:

        d(v_eb^n)/dt = C_b^n @ f_ib^b + g_n - (Skew(w_en^n) + 2 * Skew(w_ie^n)) * v_eb_n

    i.e. the gravity term plus the transformed specific force minus the
    Coriolis/transport rotation acting on the current velocity.

    Args:
        w_en_n (numpy.ndarray): The n-frame Earth transport rate w_en_n
            (3 elements).
        w_ie_n (numpy.ndarray): The n-frame Earth rotation rate w_ie_n
            (3 elements).
        c_bn (numpy.ndarray): Body-to-navigation direction cosine matrix
            C_bn (3x3).
        f_ib_b (numpy.ndarray): The body-frame specific force (accelerometer
            measurement) f_ib_b (3 elements).
        g_n (numpy.ndarray): The n-frame gravity vector g_n (3 elements).
        v_eb_n (numpy.ndarray): The current n-frame velocity v_eb_n
            (3 elements).

    Returns:
        numpy.ndarray: The n-frame velocity time derivative v_eb_n_dot
            (3 elements).
    """

    # compute skew matrices
    skew_en_n = vector2skew_symmetric(w_en_n)
    skew_ie_n = vector2skew_symmetric(w_ie_n)

    v_eb_n_dot = c_bn @ f_ib_b + g_n - (skew_en_n + 2 * skew_ie_n) @ v_eb_n

    return v_eb_n_dot

def position_dot(lld, v_eb_n, rm_effective, rn_effective):
    """
    Compute the n-frame position (LLD) time derivative (position mechanization).

    Converts the n-frame velocity into the time derivatives of the
    latitude-longitude-down (LLD) position using the local effective Earth
    radii:

        lat_dot   = v_north / R_M
        lon_dot   = v_east  / (R_N * cos(lat))
        down_dot  = v_down

    where v_north, v_east, and v_down are the north, east, and down
    components of the n-frame velocity, R_M is the effective Meridian
    radius, and R_N is the effective Prime-vertical radius.

    Args:
        lld (numpy.ndarray): The current position as
            latitude-longitude-down (3 elements). The latitude is used to
            scale the longitude rate.
        v_eb_n (numpy.ndarray): The current n-frame velocity v_eb_n with
            components ordered as (north, east, down) (3 elements).
        rm_effective (float): The effective Meridian Earth radius R_M at the
            current position.
        rn_effective (float): The effective Prime-vertical Earth radius R_N
            at the current position.

    Returns:
        numpy.ndarray: The position time derivative as
            [lat_dot, lon_dot, down_dot] (3 elements), in the same order as
            the input LLD vector.
    """

    # get lat, lon and down dots
    lat_dot = v_eb_n[0] / rm_effective
    lon_dot = v_eb_n[1] / rn_effective / np.cos(lld[0])
    d_dot = v_eb_n[2]

    return np.array([lat_dot, lon_dot, d_dot])

###################################################
# Integration of State Transition Matrix Dynamics #
###################################################

def compute_state_fin_diff(state, accel, gyro):
    # TODO: add docstrings
    # Perturbation test
    df_dx = np.zeros((10, 10))

    # Position
    for idx, pert in enumerate([0.001, 0.001, 0.001]):
        pert_pos_1 = np.zeros(3)
        pert_pos_2 = np.zeros(3)
        pert_pos_1[idx] = pert
        pert_pos_2[idx] = -pert
        state_pert1 = state + INSStateSpace(state.time, pert_pos_1, np.array([0.0, 0.0, 0.0]),
                                            np.array([0.0, 0.0, 0.0, 0.0]), EnumAttitudeForm.QUAT)
        state_pert2 = state + INSStateSpace(state.time, pert_pos_2, np.array([0.0, 0.0, 0.0]),
                                            np.array([0.0, 0.0, 0.0, 0.0]), EnumAttitudeForm.QUAT)
        diff1 = ins_diff_eq(state.time, state_pert1, accel, gyro)
        diff2 = ins_diff_eq(state.time, state_pert2, accel, gyro)
        F = (diff1 - diff2) * (1.0 / 2.0 / pert)  # is column or row?
        df_dx[:, idx] = F.to_array()

    # Velocity
    for idx, pert in enumerate([0.001, 0.001, 0.001]):
        pert_vel_1 = np.zeros(3)
        pert_vel_2 = np.zeros(3)
        pert_vel_1[idx] = pert
        pert_vel_2[idx] = -pert
        state_pert1 = state + INSStateSpace(state.time, np.array([0.0, 0.0, 0.0]), pert_vel_1,
                                            np.array([0.0, 0.0, 0.0, 0.0]), EnumAttitudeForm.QUAT)
        state_pert2 = state + INSStateSpace(state.time, np.array([0.0, 0.0, 0.0]), pert_vel_2,
                                            np.array([0.0, 0.0, 0.0, 0.0]), EnumAttitudeForm.QUAT)
        diff1 = ins_diff_eq(state.time, state_pert1, accel, gyro)
        diff2 = ins_diff_eq(state.time, state_pert2, accel, gyro)
        F = (diff1 - diff2) * (1.0 / 2.0 / pert)  # is column or row?
        df_dx[:, idx + 3] = F.to_array()

    # Attitude
    for idx, pert in enumerate([0.001, 0.001, 0.001, 0.001]):
        pert_att_1 = np.zeros(4)
        pert_att_2 = np.zeros(4)
        pert_att_1[idx] = pert
        pert_att_2[idx] = -pert
        state_pert1 = state + INSStateSpace(state.time, np.array([0.0, 0.0, 0.0]),
                                            np.array([0.0, 0.0, 0.0]), pert_att_1, EnumAttitudeForm.QUAT)
        state_pert2 = state + INSStateSpace(state.time, np.array([0.0, 0.0, 0.0]),
                                            np.array([0.0, 0.0, 0.0]), pert_att_2, EnumAttitudeForm.QUAT)
        diff1 = ins_diff_eq(state.time, state_pert1, accel, gyro)
        diff2 = ins_diff_eq(state.time, state_pert2, accel, gyro)
        F = (diff1 - diff2) * (1.0 / 2.0 / pert)
        df_dx[:, idx + 6] = F.to_array()
    return df_dx

def ins_state_stm_function(time, state_ext, accel_db, gyro_db):
    # TODO: add docstrings
    state_diff = ins_diff_eq(time, state_ext, accel_db, gyro_db)
    stm_diff = compute_state_fin_diff(state_ext, accel_db, gyro_db)
    return INSStateSpaceExtended(state_diff, stm_diff)