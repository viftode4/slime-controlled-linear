"""Compile controlled invertible binary maps without spare wires."""

from quadratic_direction import dot, independent_rows


def setup_cost(target, control):
    # A target wire that is also in the control parity drops out of that
    # parity after fan-out. Use such a wire as the pivot when one exists.
    return target.bit_count() + control.bit_count() - bool(target & control) - 2


def sparse_transvection(delta):
    best = None
    for i in range(len(delta)):
        vector = 1 << i
        target = sum(dot(row, vector) << j for j, row in enumerate(delta))
        if not target:
            continue

        # A control in the row space vanishes on the old fixed space. To add
        # vector to the fixed space it must read 1 on vector and 0 on target.
        # Try individual rows and pairs whose two evaluations add to (1, 0).
        controls = [set() for _ in range(4)]
        for row in delta:
            controls[2 * dot(row, vector) + dot(row, target)].add(row)
        candidates = controls[2] | {a ^ b for a in controls[1] for b in controls[3]}
        control = min(candidates, key=lambda value: (setup_cost(target, value), value))
        candidate = setup_cost(target, control), target, control
        if best is None or candidate < best:
            best = candidate
            if best[0] == 0:
                break
    _, target, control = best
    return target, control


def transvections(rows):
    """Factor a binary matrix into rank-one linear updates, in execution order."""
    rows = list(rows)
    width = len(rows)
    factors = []
    while True:
        delta = [row ^ (1 << i) for i, row in enumerate(rows)]
        if not any(delta):
            return factors[::-1]
        target, control = sparse_transvection(delta)

        parity = 0
        for i, row in enumerate(rows):
            if control & (1 << i):
                parity ^= row
        for i in range(width):
            if target & (1 << i):
                rows[i] ^= parity
        factors.append((target, control))


def is_involution(rows):
    """Check whether applying the map twice gives the identity."""
    for i, row in enumerate(rows):
        squared_row = 0
        for j, right_row in enumerate(rows):
            if row & (1 << j):
                squared_row ^= right_row
        if squared_row != 1 << i:
            return False
    return True


def compile_controlled_linear(rows, control_count=1):
    """Apply the map once for each asserted flag, preserving all flags.

    Wire zero is the first flag, wires 1 through n are data, and any
    additional flags follow the data register.
    """
    if not isinstance(rows, list) or not rows:
        raise ValueError("controlled_linear must be a nonempty array of row masks")
    if type(control_count) is not int or control_count < 1:
        raise ValueError("control_count must be a positive integer")
    width = len(rows)
    if any(type(row) is not int or not 0 <= row < (1 << width) for row in rows):
        raise ValueError("each row mask must fit the width of the matrix")
    if len(independent_rows(rows)) != width:
        raise ValueError("the matrix must be invertible over GF(2)")

    gates = []
    for target, control in transvections(rows):
        pivot_set = target & control or target
        target_wire = (pivot_set & -pivot_set).bit_length()
        setup = [
            (target_wire, i + 1)
            for i in range(width)
            if i + 1 != target_wire and target & (1 << i)
        ]
        # The target fan-out maps the update direction to a single wire. Its
        # control parity has zero coefficient on that wire in this basis.
        control &= ~(1 << (target_wire - 1))
        control_wire = (control & -control).bit_length()
        setup.extend(
            (i + 1, control_wire)
            for i in range(width)
            if i + 1 != control_wire and control & (1 << i)
        )
        gates.extend(setup)
        gates.append((0, control_wire, target_wire))
        gates.extend(reversed(setup))

    if control_count == 1 or not gates:
        return gates

    additional_flags = range(width + 1, width + control_count)
    if is_involution(rows):
        parity = [(flag, 0) for flag in additional_flags]
        return [*parity, *gates, *reversed(parity)]

    return [
        tuple(flag if wire == 0 else wire for wire in gate)
        for flag in (0, *additional_flags)
        for gate in gates
    ]
