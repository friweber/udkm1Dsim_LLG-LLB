"""A progress bar that works in a script, in Jupyter, and when switched off.

The toolbox's existing simulations drive their bar from inside the ODE
right-hand side, by threading a mutable ``state`` list through
``solve_ivp(args=...)``. That has three problems, all of which this module
avoids by putting the bar where the Python-level loop already is:

1. **It cannot know the total.** An adaptive integrator does not know in
   advance how many right-hand-side evaluations it will make, so the bar is
   driven by comparing simulated time against a hand-computed 1 % increment.
2. **It is not monotonic.** ``solve_ivp`` evaluates the right-hand side at
   trial points it then rejects, so the bar advances on work that gets thrown
   away.
3. **Switching it off crashes.** ``LLG.odefunc`` and ``iLLG.odefunc`` unpack
   ``last_t, dt = state`` unconditionally, so ``progress_bar=False`` -- which
   sets ``state = None`` -- raises ``TypeError``. ``heat.py`` was patched for
   exactly this; magnetization was not.

The Numba solvers march from Python between output delays, so the number of
updates is known up front and each one corresponds to real, committed work.

``tqdm.auto`` is used rather than ``tqdm.notebook``: the notebook variant
renders as a broken widget outside Jupyter, and the toolbox imports it
unconditionally.
"""

from contextlib import contextmanager


@contextmanager
def progress(total, description, enabled=True):
    """Yield an ``on_step`` callable for the solver loop, or None.

    Args:
        total (int): number of updates, i.e. the number of output delays.
        description (str): label shown next to the bar.
        enabled (bool): when False, yields None and does nothing at all --
            no import, no output, no object.

    Yields:
        callable or None: pass straight to a kernel loop's ``on_step``.

    Example:
        with progress(len(delays), 'temp_map', self.progress_bar) as on_step:
            temp_map = bridge.get_temp_map(self, delays, init_temp,
                                           on_step=on_step)
    """
    if not enabled:
        yield None
        return

    try:
        from tqdm.auto import tqdm
    except ImportError:            # tqdm is optional; never fail a solve on it
        yield None
        return

    bar = tqdm(total=total, desc=description, leave=False)
    try:
        yield bar.update
    finally:
        bar.close()
