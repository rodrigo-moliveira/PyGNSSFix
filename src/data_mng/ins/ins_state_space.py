""" Module with the INS State Representation """

import datetime, numpy

class INSStateSpace:
    """
    Inertial Navigation System (INS) state representation in the navigation (n-) frame.

    This class holds the full INS state expressed with respect to the navigation
    (n-) frame, i.e. it is the n-frame INS state representation and is suitable for
    n-frame mechanization, as is implemented by this software.

    The state consists of the time instant, position, velocity, and attitude.

    Attributes:
        time (float or datetime.datetime): The time instant at which this state is valid.
        position (numpy.ndarray): Position expressed as latitude-longitude-down (LLD).
        velocity (numpy.ndarray): Velocity vector :math:`v_{eb}^{n}` (velocity of the body w.r.t.
            the Earth, expressed in the n-frame).
        attitude (numpy.ndarray): Attitude quaternion :math:`q_{n}^{b}` (attitude from the
            navigation frame to the body frame).
    """
    def __init__(self, time, position, velocity, attitude):
        """
        Initialize the n-frame INS state representation.

        Args:
            time: The time instant at which this state is valid.
            position: Position expressed as latitude-longitude-down (LLD).
            velocity: Velocity vector :math:`v_{eb}^{n}` (velocity of the body
                w.r.t. the Earth, expressed in the n-frame).
            attitude: Attitude quaternion :math:`q_{n}^{b}` (attitude from the
                navigation frame to the body frame).
        """
        if not isinstance(time, (datetime.datetime, float)):
            raise TypeError("time must be a datetime.datetime instance or a float")
        if not isinstance(position, numpy.ndarray) or len(position) != 3:
            raise TypeError("position must be a numpy.ndarray instance of size 3")
        if not isinstance(velocity, numpy.ndarray) or len(velocity) != 3:
            raise TypeError("velocity must be a numpy.ndarray instance of size 3")
        if not isinstance(attitude, numpy.ndarray) or len(attitude) != 4:
            raise TypeError("attitude must be a numpy.ndarray instance of size 4")

        self.time = time
        self.position = position # assuming lld
        self.velocity = velocity # assuming v_eb^n
        self.attitude = attitude # assuming quat q_n^b

    def __repr__(self):
        """ Return a readable representation of the INS state. """
        return f"INSStateSpace(time={self.time}, position LLD = {self.position}, velocity v_eb^n = {self.velocity}, attitude q_n^b = {self.attitude})"

    def __add__(self, other):
        """
        Add two INS states element-wise.

        Args:
            other (INSStateSpace): The INSStateSpace instance to add to this instance.

        Returns:
            INSStateSpace: A new state whose position, velocity, and attitude
                are the element-wise sums of the two operands.

        Raises:
            TypeError: If ``other`` is not an INSStateSpace instance.
            AttributeError: If the two states are not at the same time instant.
        """
        if not isinstance(other, INSStateSpace):
            raise TypeError("can only add INSStateSpace to INSStateSpace instances")
        if self.time != other.time:
            raise AttributeError(f"Cannot add INSStateSpace instances for different times {self.time} and {other.time}")
        new_position = self.position + other.position
        new_velocity = self.velocity + other.velocity
        new_attitude = self.attitude + other.attitude
        return INSStateSpace(self.time, new_position, new_velocity, new_attitude)

    def __mul__(self, other):
        """
        Scale the INS state by a scalar.

        Args:
            other: The scalar (int or float) to multiply the state components by.

        Returns:
            INSStateSpace: A new state whose position, velocity, and attitude
                are scaled by ``other``.

        Raises:
            TypeError: If ``other`` is not an int or float.
        """
        if not isinstance(other, (float,int)):
            raise TypeError("can only multiply INSStateSpace with integer of float values")
        new_position = self.position * other
        new_velocity = self.velocity * other
        new_attitude = self.attitude * other
        return INSStateSpace(self.time, new_position, new_velocity, new_attitude)

    def copy(self):
        """
        Create a copy of this INS state.

        Returns:
            INSStateSpace: A new state with the same time, position, velocity,
                and attitude as this instance.
        """
        # deep copy
        return INSStateSpace(self.time, self.position, self.velocity, self.attitude)