import importlib.util
import json
from pathlib import Path


def solve(equations, points):
    indices = {point: index for index, point in enumerate(points)}
    basis = {}
    for line, value in equations:
        mask = sum(1 << indices[point] for point in line)
        while mask:
            pivot = mask.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (mask, value)
                break
            existing, existing_value = basis[pivot]
            mask ^= existing
            value ^= existing_value
        if not mask and value:
            return None
    assignment = 0
    for pivot in sorted(basis):
        mask, value = basis[pivot]
        if ((mask & assignment).bit_count() % 2) != value:
            assignment |= 1 << pivot
    values = {point: (assignment >> index) & 1 for point, index in indices.items()}
    assert all(sum(values[point] for point in line) % 2 == value for line, value in equations)
    return values


def main():
    path = Path(__file__).with_name("verify-perp.py")
    spec = importlib.util.spec_from_file_location("perp", path)
    perp = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(perp)
    lines = perp.isotropic_lines(3)
    hexagon = set(perp.classical_hexagon(lines))
    signs = {line: perp.matrix_sign(line, 3) for line in lines}
    results = []
    for pole in range(1, 64):
        points = [point for point in range(1, 64) if perp.symplectic(pole, point, 3) == 0]
        full = [line for line in lines if set(line) <= set(points)]
        pencil = [line for line in full if pole in line]
        reduced = [line for line in full if pole not in line]
        support = set(reduced) & hexagon
        assert len(full) == 75 and len(pencil) == 15 and len(reduced) == 60
        assert len(set(pencil) & hexagon) == 3 and len(support) == 12
        equations = [(line, signs[line] ^ int(line in support)) for line in reduced]
        assignment = solve(equations, points)
        assert assignment is not None
        actual = {line for line in reduced if sum(assignment[point] for point in line) % 2 != signs[line]}
        assert actual == support
        full_equations = [(line, signs[line] ^ int(line in support)) for line in full]
        assert solve(full_equations, points) is None
        results.append({"pole": perp.label(pole, 3), "reduced_assignment_bits": {str(point): assignment[point] for point in points}})
    print(json.dumps({"poles": 63, "full_lines": 75, "pencil_lines": 15, "reduced_lines": 60, "hexagon_intersection_split": [15, 3, 12], "reduced_support_systems_satisfiable": 63, "full_support_systems_inconsistent": 63, "witnesses": results}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
