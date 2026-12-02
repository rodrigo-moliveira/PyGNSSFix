from typing import Callable, Any


class NumericalIntegrator:
    """Numerical integrator for ordinary differential equations.

    Supports Forward Euler and classical fourth-order Runge-Kutta (RK4)
    integration methods.

    Args:
        method: Integration method. Supported values are "euler" and "rk4".
        diff_function: Callable representing the differential equation.
            It must follow the signature f(t, x, *args), returning dx/dt.

    Raises:
        TypeError: If diff_function is not callable.
        ValueError: If the integration method is not supported.
    """

    SUPPORTED_METHODS = {"euler", "rk4"}

    def __init__(
        self,
        method: str,
        diff_function: Callable[..., Any],
    ) -> None:
        if not isinstance(diff_function, Callable):
            raise TypeError("diff_function must be callable")

        if method not in self.SUPPORTED_METHODS:
            raise ValueError(
                f"Unsupported integration method '{method}'. "
                f"Supported methods: {self.SUPPORTED_METHODS}"
            )

        self.method = method
        self.diff_function = diff_function

    def compute(
        self,
        dt: float,
        t: float,
        x: Any,
        *args: Any,
    ) -> Any:
        """Perform one numerical integration step.

        Args:
            dt: Integration time step.
            t: Current integration time.
            x: Current state.
            *args: Additional arguments passed to diff_function.

        Returns:
            Any: Estimated state at time t + dt.
        """
        if self.method == "euler":
            return self._compute_euler(dt, t, x, *args)

        return self._compute_rk4(dt, t, x, *args)

    def _compute_euler(
        self,
        dt: float,
        t: float,
        x: Any,
        *args: Any,
    ) -> Any:
        """Compute one Forward Euler integration step.

        Args:
            dt: Integration time step.
            t: Current integration time.
            x: Current state.
            *args: Additional arguments passed to diff_function.

        Returns:
            Any: Estimated state at time t + dt.
        """
        x_dot = self.diff_function(t, x, *args)
        x_new = x + x_dot * dt

        return x_new

    def _compute_rk4(
        self,
        dt: float,
        t: float,
        x: Any,
        *args: Any,
    ) -> Any:
        """Compute one classical fourth-order Runge-Kutta step.

        Args:
            dt: Integration time step.
            t: Current integration time.
            x: Current state.
            *args: Additional arguments passed to diff_function.

        Returns:
            Any: Estimated state at time t + dt.
        """
        k1 = self.diff_function(t, x, *args)

        k2 = self.diff_function(
            t + 0.5 * dt,
            x + 0.5 * dt * k1,
            *args,
        )

        k3 = self.diff_function(
            t + 0.5 * dt,
            x + 0.5 * dt * k2,
            *args,
        )

        k4 = self.diff_function(
            t + dt,
            x + dt * k3,
            *args,
        )

        x_new = x + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4)

        return x_new
