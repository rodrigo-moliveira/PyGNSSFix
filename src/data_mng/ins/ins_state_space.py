""" Module with the INS State Representation """

import datetime
import numpy as np
from src.io.config import EnumAttitudeForm
from src.models.frames import sc_euler2dcm, sc_euler2quat, sc_quat2euler, sc_dcm2euler, sc_dcm2quat, sc_quat2dcm, \
    base_convertion, quat_normalize, dcm_normalize, euler_normalize


class INSStateSpace:
    """
    Inertial Navigation System (INS) state representation in the navigation (n-) frame.

    This class holds the full INS state expressed with respect to the navigation
    (n-) frame, i.e. it is the n-frame INS state representation and is suitable for
    n-frame mechanization, as is implemented by this software.

    The state consists, for each time instant, in:
        * position
        * velocity
        * attitude
        * (In the future add also biases)

    The attitude is given as the orientation from the navigation (n-) frame to the
    body (b-) frame, :math:`b_{n}^{b}`. Its concrete representation is selectable
    via :attr:`attitude_form` and may be either roll-pitch-yaw Euler angles, a
    direction cosine matrix (DCM), or a quaternion.

    Attributes:
        time (float or datetime.datetime): The time instant at which this state is valid.
        position (numpy.ndarray): Position expressed as latitude-longitude-down (LLD).
        velocity (numpy.ndarray): Velocity vector :math:`v_{eb}^{n}` (velocity of the body
            w.r.t. the Earth, expressed in the n-frame).
        attitude (numpy.ndarray): Attitude from the navigation frame to the body frame,
            :math:`b_{n}^{b}`. Its shape depends on :attr:`attitude_form`:

            - ``EnumAttitudeForm.RPY``: 3-element roll-pitch-yaw Euler angle vector
              :math:`\\varphi_{n}^{b}`.
            - ``EnumAttitudeForm.QUAT``: 4-element unit quaternion :math:`q_{n}^{b}`.
            - ``EnumAttitudeForm.DCM``: 3x3 direction cosine matrix :math:`C_{n}^{b}`.
        attitude_form (EnumAttitudeForm): enumeration selecting the attitude
            representation. Can be RPY (Euler angles), DCM, or QUAT.
    """

    ATTITUDE_CONVERSION_MAP = {
        EnumAttitudeForm.RPY: {
            EnumAttitudeForm.DCM:sc_euler2dcm,
            EnumAttitudeForm.QUAT:sc_euler2quat
        },
        EnumAttitudeForm.DCM: {
            EnumAttitudeForm.RPY:sc_dcm2euler,
            EnumAttitudeForm.QUAT:sc_dcm2quat
        },
        EnumAttitudeForm.QUAT: {
            EnumAttitudeForm.RPY:sc_quat2euler,
            EnumAttitudeForm.DCM:sc_quat2dcm
        },
    }

    def __init__(self, time, position, velocity, attitude, attitude_form):
        """
        Initialize the n-frame INS state representation.

        Args:
            time (float or datetime.datetime): The time instant at which this state
                is valid.
            position (numpy.ndarray): Position expressed as latitude-longitude-down
                (LLD). Must have 3 elements.
            velocity (numpy.ndarray): Velocity vector :math:`v_{eb}^{n}` (velocity of
                the body w.r.t. the Earth, expressed in the n-frame). Must have 3
                elements.
            attitude (numpy.ndarray): Attitude from the navigation frame to the body
                frame, :math:`b_{n}^{b}`. Its required shape depends on
                ``attitude_form``: 3 elements for RPY Euler angles, 4 elements for a
                quaternion :math:`q_{n}^{b}`, or a 3x3 matrix for a DCM :math:`C_{n}^{b}`.
            attitude_form (EnumAttitudeForm): enumeration selecting the attitude
                representation (RPY, DCM, or QUAT).

        Raises:
            TypeError: If ``time``, ``position``, ``velocity``, ``attitude``, or
                ``attitude_form`` have an invalid type, or if the shape of ``attitude``
                does not match the selected ``attitude_form``.
        """
        if not isinstance(time, (datetime.datetime, float)):
            raise TypeError("time must be a datetime.datetime instance or a float")
        if not isinstance(position, np.ndarray) or len(position) != 3:
            raise TypeError("position must be a numpy.ndarray instance of size 3")
        if not isinstance(velocity, np.ndarray) or len(velocity) != 3:
            raise TypeError("velocity must be a np.ndarray instance of size 3")
        if not isinstance(attitude_form, EnumAttitudeForm):
            raise TypeError("attitude_form must be an EnumAttitudeForm enumeration")
        if not isinstance(attitude, np.ndarray):
            raise TypeError("attitude must be a np.ndarray instance")

        if attitude_form == EnumAttitudeForm.RPY and len(attitude) != 3:
            raise TypeError(f"attitude form is set to RPY but length is not 3 (length={len(attitude)})")
        elif attitude_form == EnumAttitudeForm.QUAT and len(attitude) != 4:
            raise TypeError(f"attitude form is set to QUAT but length is not 4 (length={len(attitude)})")
        elif attitude_form == EnumAttitudeForm.DCM and attitude.shape != (3,3):
            raise TypeError(f"attitude form is set to DCM but shape is not (3,3) (shape={attitude.shape})")

        self.attitude_form = attitude_form
        self.time = time
        self.position = position # assuming lld
        self.velocity = velocity # assuming v_eb^n
        self.attitude = attitude # assuming attitude from n to b


    def __repr__(self):
        """ Return a readable representation of the INS state. """
        return f"INSStateSpace(time={self.time}, position LLD = {self.position}, velocity v_eb^n = {self.velocity}, attitude (form={self.attitude_form}) att_n^b = {self.attitude})"

    def __add__(self, other):
        """
        Add two INS states element-wise.

        Both operands must be at the same time instant and use the same attitude
        form, since the attitude components (Euler angles, DCM, or quaternion) are
        only meaningful to combine element-wise within one representation.

        Args:
            other (INSStateSpace): The INSStateSpace instance to add to this instance.

        Returns:
            INSStateSpace: A new state whose position, velocity, and attitude are the
                element-wise sums of the two operands, sharing the operands' time and
                attitude form.

        Raises:
            TypeError: If ``other`` is not an INSStateSpace instance, or if the two
                instances use different attitude forms.
            AttributeError: If the two states are not at the same time instant.
        """
        if not isinstance(other, INSStateSpace):
            raise TypeError("can only add INSStateSpace to INSStateSpace instances")
        #if self.time != other.time:
        #    raise AttributeError(f"Cannot add INSStateSpace instances for different times {self.time} and {other.time}")
        if self.attitude_form != other.attitude_form:
            raise TypeError(f"can only add INSStateSpace instances with the same attitude form ({self.attitude_form} != {other.attitude_form})")
        new_position = self.position + other.position
        new_velocity = self.velocity + other.velocity
        new_attitude = self.attitude + other.attitude
        return INSStateSpace(self.time, new_position, new_velocity, new_attitude, self.attitude_form)

    def __sub__(self, other):
        """
        Subtract two INS states element-wise.

        Both operands must be at the same time instant and use the same attitude
        form, since the attitude components (Euler angles, DCM, or quaternion) are
        only meaningful to combine element-wise within one representation.

        Args:
            other (INSStateSpace): The INSStateSpace instance to subtracted to this instance.

        Returns:
            INSStateSpace: A new state whose position, velocity, and attitude are the
                element-wise subtracts of the two operands, sharing the operands' time and
                attitude form.

        Raises:
            TypeError: If ``other`` is not an INSStateSpace instance, or if the two
                instances use different attitude forms.
            AttributeError: If the two states are not at the same time instant.
        """
        other_copy = other.copy()

        other_copy.position = -other_copy.position
        other_copy.velocity = -other_copy.velocity
        other_copy.attitude = -other_copy.attitude
        return self + other_copy

    def __mul__(self, other):
        """
        Scale the INS state by a scalar.

        The position, velocity, and attitude components are each scaled by the
        scalar. The time instant and attitude form are carried over unchanged.

        Args:
            other (int or float): The scalar to multiply the state components by.

        Returns:
            INSStateSpace: A new state whose position, velocity, and attitude are
                scaled by ``other``, sharing the same time and attitude form.

        Raises:
            TypeError: If ``other`` is not an int or float.
        """
        if not isinstance(other, (float,int)):
            raise TypeError("can only multiply INSStateSpace with integer of float values")
        new_position = self.position * other
        new_velocity = self.velocity * other
        new_attitude = self.attitude * other
        return INSStateSpace(self.time, new_position, new_velocity, new_attitude, self.attitude_form)

    def copy(self):
        """
        Create a copy of this INS state.

        Returns:
            INSStateSpace: A new state with the same time, position, velocity,
                and attitude as this instance.
        """
        # deep copy
        return INSStateSpace(self.time, self.position, self.velocity, self.attitude, self.attitude_form)

    def change_attitude_form(self, new_attitude_form):
        """
        Convert the stored attitude to a different attitude representation.

        The current attitude (stored in :attr:`attitude_form`) is converted to
        ``new_attitude_form`` using the registered conversion functions in
        :attr:`ATTITUDE_CONVERSION_MAP`, and the object is updated in place so that
        :attr:`attitude` and :attr:`attitude_form` reflect the new representation.
        The physical orientation is unchanged; only its mathematical form is
        different.

        If the object already uses ``new_attitude_form``, nothing is done.

        Args:
            new_attitude_form (EnumAttitudeForm): The desired target attitude
                representation (RPY, QUAT, or DCM).

        Returns:
            None: The attitude and its form are updated in place; this method
                does not return a value.

        Raises:
            KeyError: If no conversion function is registered for the transition
                from :attr:`attitude_form` to ``new_attitude_form``.
        """
        if self.attitude_form == new_attitude_form:
            return
        try:
            function = INSStateSpace.ATTITUDE_CONVERSION_MAP[self.attitude_form][new_attitude_form]
        except KeyError:
            raise KeyError(f"Could not find attitude form conversion from {self.attitude_form} to {new_attitude_form}")
        new_att = base_convertion(self.attitude, function)
        if new_attitude_form == EnumAttitudeForm.DCM:
            new_att = new_att.reshape((3,3))
        self.attitude_form = new_attitude_form
        self.attitude = new_att

    def normalize_attitude(self):
        """
        Normalize the stored attitude in place.

        Depending on the current :attr:`attitude_form`, the attitude is brought to
        a valid/normalized form for its representation:

        - ``QUAT``: the quaternion is renormalized to unit length.
        - ``DCM``: the matrix is re-orthonormalized (recovered to a proper rotation
          matrix).
        - ``RPY``: the Euler angles are normalized (wrapped to the canonical angular range).

        Returns:
            None: The attitude is updated in place; this method does not return a
                value.
        """
        if self.attitude_form == EnumAttitudeForm.QUAT:
            self.attitude = quat_normalize(self.attitude)
        elif self.attitude_form == EnumAttitudeForm.DCM:
            self.attitude = dcm_normalize(self.attitude)
        elif self.attitude_form == EnumAttitudeForm.RPY:
            self.attitude = euler_normalize(self.attitude)

    def return_attitude_form(self, new_attitude_form):
        """
        Return the attitude converted to the requested attitude form.

        The current attitude (stored in :attr:`attitude_form`) is converted to
        ``new_attitude_form`` using the registered conversion functions in
        :attr:`ATTITUDE_CONVERSION_MAP`, and the resulting attitude array is
        returned. No change to the present instance is made; the physical
        orientation is unchanged, only its mathematical form is different.

        If the instance already uses ``new_attitude_form``, a copy of the existing
        attitude array is returned.

        Args:
            new_attitude_form (EnumAttitudeForm): The desired target attitude
                representation (RPY, QUAT, or DCM).

        Returns:
            numpy.ndarray: The attitude converted to ``new_attitude_form``. Its
                shape depends on the target form: a 3-element vector for RPY Euler
                angles, a 4-element vector for a quaternion :math:`q_{n}^{b}`, or a
                3x3 matrix for a DCM :math:`C_{n}^{b}`.

        Raises:
            KeyError: If no conversion function is registered for the transition
                from :attr:`attitude_form` to ``new_attitude_form``.
        """
        if self.attitude_form == new_attitude_form:
            return self.attitude.copy()
        try:
            function = INSStateSpace.ATTITUDE_CONVERSION_MAP[self.attitude_form][new_attitude_form]
        except KeyError:
            raise KeyError(
                f"Could not find attitude form conversion from {self.attitude_form} to {new_attitude_form}")
        new_att = base_convertion(self.attitude.flatten(), function)
        if new_attitude_form == EnumAttitudeForm.DCM:
            new_att = new_att.reshape((3, 3))
        return new_att

    def to_array(self):
        return np.concatenate((self.position, self.velocity, self.attitude))


class INSStateSpaceExtended(INSStateSpace):
    """
    Extended INS state representation including the state transition matrix (STM).

    This class extends :class:`INSStateSpace` by carrying, in addition to the
    time, position, velocity, and attitude (all in the navigation n-frame),
    the state transition matrix (STM). The STM is used in error-state INS
    (e.g. Kalman filter) mechanization to propagate the linearised error
    dynamics forward in time alongside the nominal state.

    The STM describes how small perturbations in the state are propagated
    from one integration step to the next. Its shape depends on the
    integration method and the selected state vector layout (e.g. a 15x15
    matrix for a standard 15-state error model).

    Attributes:
        stm (numpy.ndarray): The state transition matrix for the current
            integration step. Its shape is method- and state-vector-dependent
            (e.g. (15, 15) for a standard 15-state error model).
    """
    def __init__(
        self,
        state: INSStateSpace,
        stm: np.ndarray,
    ):
        """
        Initialize the extended n-frame INS state from a base state and an STM.

        All time, position, velocity, attitude, and attitude-form fields are
        copied from the provided base state object. The state transition
        matrix is stored additionally.

        Args:
            state (INSStateSpace): The base n-frame INS state whose time,
                position, velocity, attitude, and attitude form are inherited.
            stm (numpy.ndarray): The state transition matrix for the current
                integration step.
        """
        super().__init__(
            time=state.time,
            position=state.position,
            velocity=state.velocity,
            attitude=state.attitude,
            attitude_form=state.attitude_form
        )

        self.stm = stm

    def __add__(self, other):
        """
        Add this extended state to another state, combining the STM.

        Supports addition with both :class:`INSStateSpaceExtended` (where the
        STMs are added element-wise) and plain :class:`INSStateSpace` (where
        the STM of ``self`` is carried over unchanged).

        Args:
            other: The object to add. Must be either an
                :class:`INSStateSpaceExtended` or an :class:`INSStateSpace`.

        Returns:
            INSStateSpaceExtended: A new extended state whose nominal
                components are the sum of the two operands and whose STM is
                the element-wise sum (if ``other`` is extended) or unchanged
                (if ``other`` is a plain INSStateSpace).

        Raises:
            TypeError: If ``other`` is not an INSStateSpace or
                INSStateSpaceExtended instance, or if the two states are at
                different time instants or use different attitude forms.

        Returns:
            NotImplemented: If ``other`` is not a recognized INS state type.
        """
        if isinstance(other, INSStateSpaceExtended):
            stm = self.stm + other.stm

        elif isinstance(other, INSStateSpace):
            stm = self.stm.copy()

        else:
            return NotImplemented

        state = super().__add__(other)

        return INSStateSpaceExtended(
            state=state,
            stm=stm,
        )

    def __sub__(self, other):
        """
        Subtract another state from this extended state.

        Supports subtraction with both :class:`INSStateSpaceExtended` (where
        the STMs are subtracted element-wise) and plain :class:`INSStateSpace`
        (where the STM of ``self`` is carried over unchanged).

        Args:
            other: The object to subtract. Must be either an
                :class:`INSStateSpaceExtended` or an :class:`INSStateSpace`.

        Returns:
            INSStateSpaceExtended: A new extended state whose nominal
                components are the difference of the two operands and whose
                STM is the element-wise difference (if ``other`` is extended)
                or unchanged (if ``other`` is a plain INSStateSpace).

        Raises:
            TypeError: If ``other`` is not an INSStateSpace or
                INSStateSpaceExtended instance, or if the two states are at
                different time instants or use different attitude forms.

        Returns:
            NotImplemented: If ``other`` is not a recognized INS state type.
        """
        if isinstance(other, INSStateSpaceExtended):
            stm = self.stm - other.stm

        elif isinstance(other, INSStateSpace):
            stm = self.stm.copy()

        else:
            return NotImplemented

        state = super().__sub__(other)

        return INSStateSpaceExtended(
            state=state,
            stm=stm,
        )

    def __mul__(self, scalar):
        """
        Scale the extended state and its STM by a scalar.

        Both the nominal state components (position, velocity, attitude) and
        the state transition matrix are scaled by ``scalar``. The time instant
        and attitude form are carried over unchanged.

        Args:
            scalar (int or float): The scalar to multiply the state and STM
                by.

        Returns:
            INSStateSpaceExtended: A new extended state whose nominal
                components and STM are all scaled by ``scalar``.

        Raises:
            TypeError: If ``scalar`` is not an int or float.
        """

        state = super().__mul__(scalar)

        return INSStateSpaceExtended(
            state=state,
            stm=self.stm * scalar,
        )

    __rmul__ = __mul__

    def copy(self):
        """
        Create a deep copy of this extended INS state.

        A new :class:`INSStateSpaceExtended` is returned with independent
        copies of all state components and the state transition matrix.

        Returns:
            INSStateSpaceExtended: A new extended state with the same time,
                position, velocity, attitude, attitude form, and STM as this
                instance.
        """
        state = super().copy()
        return INSStateSpaceExtended(state, self.stm.copy())