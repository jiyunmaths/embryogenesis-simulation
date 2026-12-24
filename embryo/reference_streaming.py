"""Bounded-memory output for the independent regulatory amount reference.

The SciPy Radau/BDF solver and its adaptive steps are unchanged. Only output
retention changes: interpolate the requested native times as each step finishes,
check every accepted state, and retain one worst-budget witness. The witness
lets the historical worker reduce the same maximum without keeping all states.
This module does not supply or change the scientific equations.
"""
from hashlib import sha256
import time
from types import FunctionType

import numpy as np
from scipy.integrate import BDF, Radau


def reference_diagonal(values, k=0):
    """The reference's zero-offset diagonal, without NumPy's flat assignment.

    Repeated np.diag(vector) retains allocations in the installed NumPy 2.4.0
    build. Constructing the same entries by indexed assignment avoids that path.
    Reject other uses so the scoped substitution cannot silently spread.
    """
    values = np.asanyarray(values)
    if values.ndim != 1 or k != 0:
        raise ValueError('Reference diagonal requires a vector and zero offset')
    result = np.zeros((len(values), len(values)), dtype=values.dtype)
    indices = np.arange(len(values))
    result[indices, indices] = values
    return result


class _ReferenceNumpy:
    diag = staticmethod(reference_diagonal)

    def __getattr__(self, name):
        return getattr(np, name)


def reference_equations(reference):
    """Use the archived equation bytecode with one scoped allocation substitute.

    No global NumPy function or archived module is patched. Only the globals
    namespace of this function copy changes. RHS/Jacobian arithmetic, including
    graph row-sum order, is unchanged and tested against the original function.
    """
    original = reference.REF.equations
    namespace = dict(original.__globals__, np=_ReferenceNumpy())
    return FunctionType(original.__code__, namespace, original.__name__,
                        original.__defaults__, original.__closure__)


class InternalAudit:
    """Online reduction of the historical positivity and ligand-budget checks."""

    def __init__(self, n, initial_ligand):
        self.n = n
        self.initial_ligand = float(initial_ligand)
        self.checked = 0
        self.maximum = -1.
        self.minimum_amount = np.inf
        self.witness = None
        self.witness_time = None
        self.digest = sha256()

    def observe(self, t, state):
        y = np.asarray(state)
        if y.shape != (3*self.n+3,) or not np.isfinite(y).all() or np.any(y[:-3] <= 0):
            raise FloatingPointError('Nonpositive/nonfinite independent internal state')
        production, bulk, uptake = y[-3:]
        den = max(1., self.initial_ligand, abs(production), abs(bulk)+abs(uptake))
        error = float(abs(y[2*self.n:3*self.n].sum()-self.initial_ligand-production+bulk+uptake)/den)
        if error > self.maximum:
            self.maximum = error
            self.witness = y.copy()
            self.witness_time = float(t)
        self.minimum_amount = min(self.minimum_amount, float(y[:-3].min()))
        self.checked += 1
        self.digest.update(np.asarray([t], dtype=np.float64).tobytes())
        self.digest.update(np.asarray(y, dtype=np.float64).tobytes())

    def record(self):
        return dict(internal_states_checked=self.checked, accepted_steps=self.checked-1,
                    max_budget=self.maximum, minimum_amount=self.minimum_amount,
                    worst_budget_time=self.witness_time,
                    worst_budget_state=self.witness.tolist(),
                    internal_trace_sha256=self.digest.hexdigest(), retained_internal_states=1)


def integrate_native(rhs, jac, times, state, method, rtol, amount_atol,
                     max_step, initial_ligand, progress=None):
    """Return all native states, internal-check summary, and solver counters.

    At an exact internal breakpoint, the archived solve_ivp/OdeSolution path
    chooses the previous interval for Radau and the next for BDF. Preserve this
    convention (including endpoints) instead of changing to t_eval's universal
    previous-interval convention. Rejected trial states are not accepted states.
    """
    times = np.asarray(times)
    state = np.asarray(state)
    if times.ndim != 1 or len(times) == 0 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError('Expected finite strictly increasing native times')
    if state.ndim != 1 or (len(state)-3) % 3:
        raise ValueError('Expected three amount blocks and three budget integrals')
    solver_class = {'Radau': Radau, 'BDF': BDF}[method]
    audit = InternalAudit((len(state)-3)//3, initial_ligand)
    audit.observe(times[0], state)
    values = np.empty((len(times), len(state)), dtype=np.float64)
    if len(times) == 1:
        values[0] = state
        return values, audit, [0, 0, 0]
    solver = solver_class(rhs, float(times[0]), state, float(times[-1]),
                          vectorized=False, jac=jac, rtol=rtol,
                          atol=amount_atol, max_step=max_step)
    cursor = 0
    last_report = time.monotonic()
    while solver.status == 'running':
        message = solver.step()
        if solver.status == 'failed':
            raise FloatingPointError(message)
        audit.observe(solver.t, solver.y)
        side = 'left' if method == 'BDF' and solver.status != 'finished' else 'right'
        stop = int(np.searchsorted(times, solver.t, side=side))
        if stop > cursor:
            interpolant = solver.dense_output()
            values[cursor:stop] = interpolant(times[cursor:stop]).T
            del interpolant
            cursor = stop
        now = time.monotonic()
        if progress is not None and now-last_report >= 30.:
            progress(float(solver.t), audit.record())
            last_report = now
    if cursor != len(times):
        raise RuntimeError('Native output incomplete')
    if not np.isfinite(values).all() or np.any(values[:, :-3] <= 0):
        raise FloatingPointError('Nonpositive/nonfinite independent native state')
    return values, audit, [solver.nfev, solver.njev, solver.nlu]


def reference_adapter(reference, initial_ligand, reports, progress=None):
    """Adapt the unchanged archived worker's integrate signature.

    All internal states are checked, not merely the returned witness. The old
    worker checks every native value and reduces the same internal budget maximum
    from this witness. Full per-epoch evidence is written by the recovery worker.
    """
    equations = reference_equations(reference)
    def integrate(geo, state, q, u, chemistry, method, rtol, atol, max_step):
        rhs, jac = equations(geo, q, u, chemistry)
        scale = np.r_[atol*reference.REF.scales(geo.v.min(0), chemistry['eta']), [atol]*3]
        epoch = len(reports)
        callback = None if progress is None else lambda t, a: progress(epoch, t, a)
        values, audit, counts = integrate_native(
            rhs, jac, geo.t, state, method, rtol, scale, max_step,
            initial_ligand, callback)
        reports.append(dict(epoch=epoch, start=float(geo.t[0]), end=float(geo.t[-1]),
                            native_knots=len(geo.t), counters=counts, **audit.record()))
        return values, audit.witness[None, :], counts
    return integrate
