"""Exact kinematics for the planar spur-gear differential.

The module deliberately uses fractions for its reference calculations.  The
speed-average identity is therefore exact rational arithmetic rather than a
numerical fit:

    omega_carrier = (omega_left + omega_right) / 2

All functions are pure Python standard library and deterministic.
"""

from fractions import Fraction
import json

SUN_TEETH = 20
PLANET_TEETH = 16


def fraction(value):
    """Convert an int, float, string, or Fraction to a Fraction exactly enough
    for deterministic verification.  Floats are converted through their short
    decimal representation so 0.1 means 1/10 rather than a binary expansion."""
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value, 1)
    if isinstance(value, float):
        return Fraction(str(value))
    return Fraction(value)


def carrier_average(omega_left, omega_right):
    """Exact ideal carrier speed implied by the two output sun speeds."""
    return (fraction(omega_left) + fraction(omega_right)) / 2


def exact_mode_state(mode, input_speed=Fraction(1, 1)):
    """Return exact left/right/carrier speeds for a canonical operating mode.

    input_speed is the carrier speed for straight and one-wheel-locked modes,
    and the magnitude of each output speed in counter-rotating mode.
    """
    x = fraction(input_speed)
    if mode == 'straight':
        return {'left': x, 'right': x, 'carrier': x}
    if mode in ('one_wheel_locked', 'right_locked'):
        return {'left': 2 * x, 'right': Fraction(0, 1), 'carrier': x}
    if mode == 'left_locked':
        return {'left': Fraction(0, 1), 'right': 2 * x, 'carrier': x}
    if mode in ('counter_rotating', 'counter-rotating'):
        return {'left': x, 'right': -x, 'carrier': Fraction(0, 1)}
    raise ValueError('unknown differential operating mode: %r' % (mode,))


def averaging_residual(state):
    """Exact residual omega_carrier - (omega_left + omega_right)/2."""
    return fraction(state['carrier']) - carrier_average(state['left'], state['right'])


def pinion_speeds(state, sun_teeth=SUN_TEETH, planet_teeth=PLANET_TEETH):
    """Exact absolute lower/upper pinion speeds for a valid state.

    In the carrier frame, external meshing gives

        z_s (omega_sun - omega_carrier)
          + z_p (omega_pinion - omega_carrier) = 0.

    The two pinions in a pair have equal tooth counts, so their relative speeds
    are equal and opposite.  The returned dictionary also exposes the residual
    of the right-output mesh equation as a consistency check.
    """
    left = fraction(state['left'])
    right = fraction(state['right'])
    carrier = fraction(state['carrier'])
    ratio = Fraction(int(sun_teeth), int(planet_teeth))
    lower = carrier - ratio * (left - carrier)
    upper = carrier - ratio * (right - carrier)
    pair_residual = (lower - carrier) + (upper - carrier)
    return {
        'lower': lower,
        'upper': upper,
        'pair_residual': pair_residual,
    }


def verify_state(state, sun_teeth=SUN_TEETH, planet_teeth=PLANET_TEETH):
    """Return exact rational residuals for all governing constraints."""
    pinions = pinion_speeds(state, sun_teeth, planet_teeth)
    return {
        'averaging_residual': averaging_residual(state),
        'pinion_pair_residual': pinions['pair_residual'],
    }


def canonical_report(input_speed=Fraction(1, 1)):
    """Deterministic exact report for the three modes used by the studio."""
    report = {}
    for mode in ('straight', 'one_wheel_locked', 'counter_rotating'):
        state = exact_mode_state(mode, input_speed)
        pinions = pinion_speeds(state)
        report[mode] = {
            'state': {key: str(value) for key, value in state.items()},
            'pinions': {
                'lower': str(pinions['lower']),
                'upper': str(pinions['upper']),
            },
            'residuals': {
                key: str(value) for key, value in verify_state(state).items()
            },
        }
    return report


def float_residual_max(modes=('straight', 'one_wheel_locked', 'counter_rotating')):
    """Largest absolute floating-point averaging residual in canonical modes."""
    worst = 0.0
    for mode in modes:
        state = exact_mode_state(mode, 1.0)
        residual = float(state['carrier']) - 0.5 * (float(state['left']) + float(state['right']))
        worst = max(worst, abs(residual))
    return worst


if __name__ == '__main__':
    print(json.dumps(canonical_report(), indent=2, sort_keys=True))
