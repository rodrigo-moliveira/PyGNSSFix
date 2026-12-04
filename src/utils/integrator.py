""" Module with the numerical integration class """
from typing import Callable, Any

from src.io.config import NumericalIntegrationMethod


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

    SUPPORTED_METHODS = {
        NumericalIntegrationMethod.EULER,
        NumericalIntegrationMethod.RK4
    }

    def __init__(
        self,
        method: (str | NumericalIntegrationMethod),
        diff_function: Callable[..., Any],
    ) -> None:
        if not isinstance(diff_function, Callable):
            raise TypeError("diff_function must be callable")

        if isinstance(method, str):
            method = NumericalIntegrationMethod.init_model(method)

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
        if self.method == NumericalIntegrationMethod.EULER:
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
            x + k1 * (0.5 * dt),
            *args,
        )

        k3 = self.diff_function(
            t + 0.5 * dt,
            x + k2 * (0.5 * dt),
            *args,
        )

        k4 = self.diff_function(
            t + dt,
            x + k3 * dt,
            *args,
        )

        x_new = x + (k1 + k2*2.0 + k3*2.0 + k4) * (dt / 6.0)

        return x_new
