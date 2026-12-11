#!/usr/bin/env python3
"""Synthesize a reversible quadratic table whose nonlinear outputs share a direction."""

import argparse


def second_differences(table, width):
    for i in range(width):
        x = 1 << i
        for j in range(i + 1, width):
            y = 1 << j
            coefficient = table[x | y] ^ table[x] ^ table[y] ^ table[0]
            if coefficient:
                yield i, j, coefficient


def polar_form(table, width):
    direction = 0
    rows = [0] * width
    for i, j, coefficient in second_differences(table, width):
        if direction and direction != coefficient:
            return None
        direction = coefficient
        rows[i] |= 1 << j
        rows[j] |= 1 << i
    return direction, rows


def quadratic_pairs(rows):
    """Split an alternating form into pairs of independent linear controls."""
    for i in range(len(rows)):
        if not rows[i]:
            continue
        j = (rows[i] & -rows[i]).bit_length() - 1
        left, right = rows[j], rows[i]
        yield left, right
        for index in range(len(rows)):
            if left & (1 << index):
                rows[index] ^= right
            if right & (1 << index):
                rows[index] ^= left


def dot(mask, value):
    return (mask & value).bit_count() & 1


def linear_part(table, width, nonlinear):
    # Remove the recovered quadratic expression. Check every row of the specification
    # so a cubic or mixed-direction function cannot pass on low-weight inputs alone.
    offset = table[0]
    columns = []
    values = []
    for x, output in enumerate(table):
        observed = output ^ offset ^ nonlinear(x)
        if not x:
            values.append(0)
            continue
        low_bit = x & -x
        if x == low_bit:
            columns.append(observed)
        predicted = values[x ^ low_bit] ^ columns[low_bit.bit_length() - 1]
        if observed != predicted:
            return None
        values.append(predicted)
    if len(set(values)) != len(table):
        return None
    rows = [
        sum(1 << i for i, column in enumerate(columns) if column & (1 << j))
        for j in range(width)
    ]
    return rows, values


def independent_rows(candidates):
    rows = []
    pivots = {}
    for row in candidates:
        residual = row
        while residual:
            pivot = residual.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = residual
                rows.append(row)
                break
            residual ^= pivots[pivot]
    return rows


def update_coordinates(controls, target, width):
    """Give the target wire the sole coordinate that changes along the update."""
    if any(dot(control, target) for control in controls):
        return None
    target_coordinate = target & -target
    candidates = [*controls, target_coordinate]
    for i in range(width):
        coordinate = 1 << i
        if dot(coordinate, target):
            coordinate ^= target_coordinate
        candidates.append(coordinate)
    return independent_rows(candidates)


def linear_gates(rows):
    """Compile the given full-rank matrix by undoing row elimination."""
    rows = list(rows)
    elimination = []
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j] & (1 << i))
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            elimination.extend(((i, pivot), (pivot, i), (i, pivot)))
        for j in range(len(rows)):
            if j != i and rows[j] & (1 << i):
                rows[j] ^= rows[i]
                elimination.append((i, j))
    return elimination[::-1]


def quadratic_value(pairs, x):
    return sum(dot(a, x) & dot(b, x) for a, b in pairs) & 1


def direction_update(pairs, target, width):
    if not pairs:
        return []
    controls = [mask for pair in pairs for mask in pair]
    coordinates = update_coordinates(controls, target, width)
    if coordinates is None:
        return None
    setup = linear_gates(coordinates)
    target_wire = len(controls)
    body = [(i, i + 1, target_wire) for i in range(0, target_wire, 2)]
    return [*setup, *body, *reversed(setup)]


def table_width(table):
    size = len(table)
    if not size or size & (size - 1) or set(table) != set(range(size)):
        raise ValueError("the table must be a permutation of 0 through 2**n - 1")
    return size.bit_length() - 1


def affine_gates(rows, offset):
    gates = linear_gates(rows)
    gates.extend((i,) for i in range(len(rows)) if offset & (1 << i))
    return gates


def synthesize(table):
    """Return X, CX and CCX gates by operand tuple, or None outside the family."""
    width = table_width(table)
    form = polar_form(table, width)
    if form is None:
        return None
    direction, rows = form
    pairs = list(quadratic_pairs(rows))
    affine = linear_part(table, width, lambda x: direction * quadratic_value(pairs, x))
    if affine is None:
        return None
    linear_rows, values = affine
    gates = direction_update(pairs, values.index(direction), width)
    if gates is None:
        return None
    return gates + affine_gates(linear_rows, table[0])


def command(synthesizer, description, unsupported, count_label):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--table", required=True, type=int, nargs="+", metavar="OUT")
    args = parser.parse_args()
    try:
        gates = synthesizer(args.table)
    except ValueError as error:
        parser.error(str(error))
    if gates is None:
        parser.exit(1, unsupported + "\n")
    names = {1: "X", 2: "CX", 3: "CCX"}
    witness = [
        f"{names[len(gate)]}({','.join(str(wire) for wire in gate)})"
        for gate in gates
    ]
    print(count_label, sum(len(gate) == 3 for gate in gates))
    print("Witness:", " ".join(witness) or "identity")


if __name__ == "__main__":
    command(synthesize, __doc__, "The table is outside the quadratic single-direction family.",
            "Minimum Toffolis:")
