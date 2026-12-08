import itertools
import json
from collections import Counter, deque


POINTS = tuple(range(1, 64))


def pairing(first, second):
    return (((first & 7) & (second >> 3)).bit_count()
            + ((second & 7) & (first >> 3)).bit_count()) % 2


def scalar_sign(context):
    current = 0
    phase = 0
    for point in context:
        left_x, left_z = current & 7, current >> 3
        right_x, right_z = point & 7, point >> 3
        combined = current ^ point
        phase += ((left_x & left_z).bit_count()
                  + (right_x & right_z).bit_count()
                  - ((combined & 7) & (combined >> 3)).bit_count()
                  + 2 * (left_z & right_x).bit_count())
        current = combined
    assert current == 0 and phase % 2 == 0
    return phase % 4 // 2


def matrix_scalar_sign(context):
    identity = ((1, 0), (0, 1))
    matrices = (identity, ((0, 1), (1, 0)),
                ((1, 0), (0, -1)), ((0, -1j), (1j, 0)))
    scalar = 1
    for position in range(3):
        product = identity
        for point in context:
            index = ((point >> position) & 1) + 2 * ((point >> (position + 3)) & 1)
            matrix = matrices[index]
            product = tuple(tuple(sum(product[row][inner] * matrix[inner][column]
                                      for inner in range(2))
                                  for column in range(2)) for row in range(2))
        assert product[0][1] == product[1][0] == 0
        assert product[0][0] == product[1][1]
        scalar *= product[0][0]
    assert scalar in (1, -1)
    return int(scalar == -1)


def classical_line(line):
    coordinates = []
    for point in line[:2]:
        binary = [(point >> position) & 1 for position in range(6)]
        coordinates.append(binary + [(binary[0] * binary[3]
                                      + binary[1] * binary[4]
                                      + binary[2] * binary[5]) % 2])
    first, second = coordinates

    def plucker(row, column):
        return (first[row - 1] * second[column - 1]
                + first[column - 1] * second[row - 1]) % 2

    pairs = (((6, 2), (1, 7)), ((1, 3), (7, 2)), ((2, 4), (3, 7)),
             ((3, 5), (7, 4)), ((4, 6), (5, 7)), ((5, 1), (7, 6)))
    return (all(plucker(*left) == plucker(*right) for left, right in pairs)
            and (plucker(1, 4) + plucker(2, 5) + plucker(3, 6)) % 2 == 0)


def solve(rows):
    pivots = {}
    for mask, value in rows:
        while mask:
            position = mask.bit_length() - 1
            if position not in pivots:
                pivots[position] = (mask, value)
                break
            other_mask, other_value = pivots[position]
            mask ^= other_mask
            value ^= other_value
        else:
            assert value == 0
    solution = 0
    for position in sorted(pivots):
        mask, value = pivots[position]
        if ((mask & solution).bit_count() % 2) ^ value:
            solution |= 1 << position
    return solution


def context_mask(context):
    return sum(1 << (point - 1) for point in context)


def violated(context, solution):
    return scalar_sign(context) ^ ((context_mask(context) & solution).bit_count() % 2)


def pauli_label(point):
    return ''.join('IXZY'[((point >> position) & 1)
                         + 2 * ((point >> (position + 3)) & 1)]
                   for position in range(3))


def point_from_label(label):
    return sum((('IXZY'.index(letter) & 1) << position)
               | ((('IXZY'.index(letter) >> 1) & 1) << (position + 3))
               for position, letter in enumerate(label))


def main():
    lines = sorted({tuple(sorted((first, second, first ^ second)))
                    for first, second in itertools.combinations(POINTS, 2)
                    if pairing(first, second) == 0})
    planes = set()
    for line in lines:
        first, second = line[:2]
        for third in POINTS:
            if third not in line and pairing(first, third) == pairing(second, third) == 0:
                planes.add(tuple(sorted((first, second, first ^ second, third,
                                         first ^ third, second ^ third,
                                         first ^ second ^ third))))
    planes = sorted(planes)
    hexagon = {line for line in lines if classical_line(line)}
    assert (len(lines), len(planes), len(hexagon)) == (315, 135, 63)
    assert set(Counter(point for line in hexagon for point in line).values()) == {3}
    graph = {point: set() for point in POINTS}
    for line in hexagon:
        for first, second in itertools.combinations(line, 2):
            graph[first].add(second)
            graph[second].add(first)
    for start in POINTS:
        distance = {start: 0}
        queue = deque([start])
        while queue:
            current = queue.popleft()
            for neighbor in graph[current]:
                if neighbor not in distance:
                    distance[neighbor] = distance[current] + 1
                    queue.append(neighbor)
        assert Counter(distance.values()) == {0: 1, 1: 6, 2: 24, 3: 32}
        assert all(pairing(first, second) == 0
                   for first, second in itertools.combinations(graph[start], 2))
    solution = solve((context_mask(line), scalar_sign(line) ^ (line in hexagon))
                     for line in lines)
    assert {line for line in lines if violated(line, solution)} == hexagon
    affine = set()
    affine_bad = set()
    plane_histogram = Counter()
    local_histogram = Counter()
    for plane in planes:
        plane_lines = [line for line in lines if set(line) <= set(plane)]
        assert len(plane_lines) == 7
        contexts = [tuple(sorted(set(plane) - set(line))) for line in plane_lines]
        affine.update(contexts)
        unsatisfied = {context for context in contexts if violated(context, solution)}
        affine_bad.update(unsatisfied)
        intersection = [line for line in plane_lines if line in hexagon]
        plane_histogram[len(intersection)] += 1
        if intersection:
            center = set.intersection(*(set(line) for line in intersection))
            assert len(intersection) == 3 and len(center) == 1
            assert unsatisfied == {context for line, context in zip(plane_lines, contexts)
                                   if line not in hexagon}
        else:
            assert not unsatisfied
        local_counts = Counter()
        for bits in range(128):
            assignment = sum(((bits >> position) & 1) << (point - 1)
                             for position, point in enumerate(plane))
            local_count = sum(violated(context, assignment) for context in contexts)
            local_counts[local_count] += 1
        assert local_counts == {0: 16, 4: 112}
        local_histogram.update(local_counts)
    assert len(affine) == 945 and len(affine_bad) == 252
    assert all(scalar_sign(context) == matrix_scalar_sign(context)
               for context in list(lines) + list(affine))
    assert plane_histogram == {0: 72, 3: 63}
    affine_incidence = Counter(point for context in affine_bad for point in context)
    assert set(affine_incidence.values()) == {16}
    lifted_bad = []
    lifted = []
    for line in lines:
        for first_bit, second_bit in itertools.product((0, 1), repeat=2):
            bits = (first_bit, second_bit, first_bit ^ second_bit)
            context = tuple((point, bit) for point, bit in zip(line, bits))
            lifted.append(context)
            if violated(line, solution):
                lifted_bad.append(context)
    lifted_incidence = Counter(point for context in lifted_bad for point in context)
    assert (len(lifted), len(lifted_bad)) == (1260, 252)
    assert len(lifted_incidence) == 126 and set(lifted_incidence.values()) == {6}
    supplied_plane = tuple(sorted(map(point_from_label,
                                     ('ZII', 'ZZZ', 'ZXY', 'ZYX', 'IYX', 'IZZ', 'IXY'))))
    assert supplied_plane in planes
    supplied_pencil = [tuple(sorted(map(point_from_label, labels))) for labels in
                       (('ZII', 'ZZZ', 'IZZ'), ('ZII', 'ZXY', 'IXY'),
                        ('ZII', 'ZYX', 'IYX'))]
    assert all(line in lines for line in supplied_pencil)
    supplied_affine = [tuple(sorted(set(supplied_plane) - set(line)))
                       for line in lines if set(line) <= set(supplied_plane)
                       and line not in supplied_pencil]
    assert len(supplied_affine) == 4
    local_solution = solve((context_mask(line), scalar_sign(line) ^ (line in supplied_pencil))
                           for line in lines if set(line) <= set(supplied_plane))
    assert all(violated(context, local_solution) for context in supplied_affine)
    result = {
        'coordinates': 'Hermitian Pauli labels: P(x,z)=i^(x dot z) X^x Z^z; first three bits x, next three z.',
        'geometry': {'points': 63, 'isotropic_lines': 315, 'lagrangian_planes': 135,
                     'affine_contexts': 945, 'classical_hexagon_lines': 63},
        'line_assignment_negative_labels': [pauli_label(point) for point in POINTS
                                             if (solution >> (point - 1)) & 1],
        'hexagon_line_violations': 63,
        'independent_pauli_sign_checks': {'contexts': 1260,
                                          'method': 'Exact products of explicit two-by-two Pauli matrices'},
        'lagrangian_hexagon_line_count_histogram': dict(sorted(plane_histogram.items())),
        'local_assignment_enumeration': {'planes': 135, 'assignments_per_plane': 128,
                                         'each_plane_histogram': {'0': 16, '4': 112}},
        'affine_witness': {'violations': 252, 'points': 63,
                          'contexts_per_point': 16, 'points_per_context': 4},
        'lifted_perp_witness': {'contexts': 1260, 'violations': 252, 'points': 126,
                                'contexts_per_point': 6, 'points_per_context': 3},
        'illustrated_affine_contexts': [sorted(map(pauli_label, context))
                                        for context in supplied_affine],
        'coverage': 'Exact finite geometry and witness checks; all local assignments on each Lagrangian plane. The affine global minimum is not determined by these checks.',
        'references': [{'url': 'https://arxiv.org/abs/2312.07738v3',
                        'locator': 'Equations (13)-(14); classical embedding and Section 4.1'},
                       {'url': 'https://arxiv.org/abs/2407.02928v1',
                        'locator': 'Section 6; 945 affine contexts'}]
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
