from src.models.frames import quat_normalize


class INSStateSpace:
    def __init__(self, time, position, velocity, attitude):
        self.time = time
        self.position = position # assuming lld
        self.velocity = velocity # assuming v_eb_n
        self.attitude = attitude # assuming quat q_n_b

    def __repr__(self):
        return f"INSStateSpace(time={self.time}, position={self.position}, velocity={self.velocity}, attitude={self.attitude})"

    def __add__(self, other):
        if not isinstance(other, INSStateSpace):
            raise TypeError("can only add INSStateSpace to INSStateSpace instances")
        #new_time = self.time + other.time
        new_position = self.position + other.position
        new_velocity = self.velocity + other.velocity
        new_attitude = self.attitude + other.attitude
        new_attitude = quat_normalize(new_attitude)
        return INSStateSpace(self.time, new_position, new_velocity, new_attitude)

    def __mul__(self, other):
        if not isinstance(other, (float,int)):
            raise TypeError("can only multiply INSStateSpace with integer of float values")
        new_position = self.position * other
        new_velocity = self.velocity * other
        new_attitude = self.attitude * other
        return INSStateSpace(self.time, new_position, new_velocity, new_attitude)

    def copy(self):
        # deep copy
        return INSStateSpace(self.time, self.position, self.velocity, self.attitude)