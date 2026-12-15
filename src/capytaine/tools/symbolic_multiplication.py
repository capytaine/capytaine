# Copyright 2026 Capytaine developers
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""This module is used for the handling of zero and infinite frequencies.
In this cases, the magnitudes that the solver has to manipulate are in the form of ω times a non-zero term.
Instead of evaluating this multiplication as zero of infinity, we keep it symbolic using the class defined here.

The frequency can be provided to the solver as something like
`SymbolicMultiplication("0", 1.0)` (that is zero) and the solver will return an
output of the form `SymbolicMultiplication("0", np.array(...))`
(that is also actually zero, except we may be intested in the non-zero array).
"""

import numpy as np
from functools import wraps

class SymbolicMultiplication:
    def __init__(self, symbol, value=1.0):
        self.symbol = symbol
        self.value = value
        if hasattr(value, "shape"):
            self.shape = value.shape  # When wrapping Numpy arrays

    def __format__(self, format_spec):
        return f"{self.symbol}×{self.value.__format__(format_spec)}"

    __array_priority__ = 1.0

    def __array_function__(self, func, types, *args, **kwargs):
        actual_args = args[0]  # args = (actual_args, kwargs) for some reason
        if func in {np.real, np.imag, np.sum, np.transpose, np.squeeze} and len(actual_args) == 1 and len(kwargs) == 0:
            return SymbolicMultiplication(self.symbol, func(self.value))
        elif func in {np.moveaxis}:
            return SymbolicMultiplication(self.symbol, func(self.value, *actual_args[1:], **kwargs))
        elif func in {np.concatenate, np.stack}:
            arrays = actual_args[0]
            if (all(isinstance(a, SymbolicMultiplication) for a in arrays) and
                    all(a.symbol == arrays[0].symbol for a in arrays)):
                return SymbolicMultiplication(arrays[0].symbol, func([a.value for a in arrays], **kwargs))
            else:
                raise ValueError(
                    f"Cannot apply function {func} to mismatch of arrays with "
                    f"different symbolic multiplication: {arrays}"
                )
        elif (
                func in {np.einsum} and
                len([a for a in actual_args if isinstance(a, SymbolicMultiplication)]) == 1 and
                "out" not in kwargs
                ):
            # Einsum with one of the array being wrapped in SymbolicMultiplication
            unwrapped = [a.value if isinstance(a, SymbolicMultiplication) else a for a in actual_args]
            return SymbolicMultiplication(self.symbol, func(*unwrapped, **kwargs))
        else:
            return NotImplemented

    def astype(self, proper_type):
        return SymbolicMultiplication(self.symbol, proper_type(self.value))

    def __str__(self):
        return f"{self.symbol}×{self.value}"

    def __repr__(self):
        return f"SymbolicMultiplication(\"{self.symbol}\", {repr(self.value)})"

    def __add__(self, x):
        return self._concretize() + x

    def __radd__(self, x):
        return x + self._concretize()

    def __neg__(self):
        return SymbolicMultiplication(self.symbol, -self.value)

    def __mul__(self, x):
        return SymbolicMultiplication(self.symbol, self.value * x)

    def __rmul__(self, x):
        return SymbolicMultiplication(self.symbol, x * self.value)

    def __pow__(self, n):
        if n == 2:
            return self * self
        else:
            raise NotImplementedError

    def __truediv__(self, x):
        if hasattr(x, 'symbol') and self.symbol == x.symbol:
            return self.value / x.value
        else:
            return SymbolicMultiplication(self.symbol, self.value / x)

    def __rtruediv__(self, x):
        if hasattr(x, 'symbol') and self.symbol == x.symbol:
            return x.value / self.value
        elif self.symbol == "0":
            return SymbolicMultiplication("∞", x/self.value)
        elif self.symbol == "∞":
            return SymbolicMultiplication("0", x/self.value)
        else:
            raise NotImplementedError

    def __matmul__(self, x):
        return SymbolicMultiplication(self.symbol, self.value @ x)

    def __rmatmul__(self, x):
        return SymbolicMultiplication(self.symbol, x @ self.value)

    def __getitem__(self, item):
        return SymbolicMultiplication(self.symbol, self.value[item])

    def __setitem__(self, item, val):
        if isinstance(val, SymbolicMultiplication) and self.symbol == val.symbol:
            self.value.__setitem__(item, val.value)
        else:
            raise NotImplementedError

    def __lt__(self, x):
        return self._concretize() < x

    def __le__(self, x):
        return self._concretize() <= x

    def __eq__(self, x):
        return self._concretize() == x

    def __ge__(self, x):
        return self._concretize() >= x

    def __gt__(self, x):
        return self._concretize() > x

    def __hash__(self):
        return hash((self.symbol, self.value))

    def _concretize(self):
        """Evaluate the multiplication elementwise, keeping the (floating point or complex) dtype.

        Infinite results keep the sign of the real and imaginary parts of the value,
        and undefined products (0×∞ or ∞×0) are NaN, also for the real or imaginary part:
        for instance ∞×(-2+3j) is -∞+∞j and ∞×3j is NaN+∞j.
        """
        value = self.value
        while isinstance(value, SymbolicMultiplication):
            # E.g. the pressure is ω × (ω × array): 0×0 = 0 and ∞×∞ = ∞
            if value.symbol != self.symbol:
                raise NotImplementedError(f"Cannot concretize nested symbols {self.symbol} and {value.symbol}")
            value = value.value
        value = np.asarray(value)
        if not np.issubdtype(value.dtype, np.inexact):
            value = value.astype(float)
        with np.errstate(invalid="ignore"):  # No warning for 0×∞ = NaN
            if self.symbol == "0":
                result = value * 0
            elif self.symbol == "∞":
                result = value * np.inf
            else:
                raise NotImplementedError(f"Cannot concretize symbolic value with symbol {self.symbol}")
        return result

    def __array__(self, dtype=None, copy=None):
        if copy is False:
            raise ValueError("Concretizing a SymbolicMultiplication always makes a copy.")
        return np.asarray(self._concretize(), dtype=dtype)

    def __float__(self):
        # If self is array-like, float() will raise TypeError
        return float(self._concretize())

    def reshape(self, *args):
        return SymbolicMultiplication(self.symbol, self.value.reshape(*args))

    def sum(self, *args, **kwargs):
        return SymbolicMultiplication(self.symbol, self.value.sum(*args, **kwargs))

    @property
    def T(self):
        return SymbolicMultiplication(self.symbol, self.value.T)


def method_supporting_symbolic_multiplication(f):
    """
    When this decorator is applied to a method `f(self, a, x, ...)`, this method
    can now take as input a `SymbolicMultiplication` object as `x`. The method
    is applied on the `value` part of the `SymbolicMultiplication` without
    modifying the `symbol`. Further arguments are passed to the method unchanged.
    """
    @wraps(f)
    def wrapped_f(self, a, x, *args, **kwargs):
        if hasattr(x, 'symbol'):
            return SymbolicMultiplication(x.symbol, f(self, a, x.value, *args, **kwargs))
        else:
            return f(self, a, x, *args, **kwargs)
    return wrapped_f
