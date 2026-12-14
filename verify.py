import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DIGITS = 28
SCALE = 10**DIGITS
ROUND_OFF = 2.0**-53
POINT_ERROR = ROUND_OFF * (1 + 1e-9) + 1e-50
TOLERANCE = Fraction(1, 10000)
RECORDS = {
    '532': ('134735.07154548', '0.13', '134737.8'),
    '743': ('264837.45380335', '0.26', '264842.8'),
    '752': ('271360.98891959', '0.27', '271366.4'),
    '812': ('316890.4580541', '0.32', '316896.8'),
    '912': ('400657.6165027', '0.40', '400665.6'),
    '972': ('455651.08093509', '0.46', '455660.2'),
    '1382': ('926576.09685898', '0.93', '926594.6'),
    '2000': ('1950575.58888456', '1.95', '1950614.6'),
    '2832': ('3926824.75006776', '3.9', '3926903.3'),
    '4352': ('9311272.990970789', '9.3', '9311459.2'),
}


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def check_hashes():
    names = set()
    for line in (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines():
        digest, name = line.split('  ', 1)
        path = ROOT / name
        require(name not in names and path.resolve().is_relative_to(ROOT), f'bad entry: {name}')
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, f'checksum: {name}')
        names.add(name)
    required = {'submission/thomson.json', 'check_output.txt', 'trace/checker_verdict.json'}
    require(required <= names, 'incomplete checksums')


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f'duplicate key: {key!r}')
        result[key] = value
    return result


def reject_constant(token):
    raise SystemExit(f'nonfinite number: {token}')


def read_inputs():
    raw = (ROOT / 'submission/thomson.json').read_bytes()
    require(len(raw) <= 8 * 2**20, 'submission exceeds 8 MiB')
    data = json.loads(raw.decode('utf-8'), object_pairs_hook=unique_object,
                      parse_float=str, parse_int=str, parse_constant=reject_constant)
    require(isinstance(data, dict) and data.keys() == RECORDS.keys(), 'wrong instance set')
    for key, rows in data.items():
        require(isinstance(rows, list) and len(rows) == int(key), f'N={key}: wrong point count')

    raw = (ROOT / 'check_output.txt').read_bytes()
    require(raw == (ROOT / 'trace/checker_verdict.json').read_bytes(), 'verdict copies differ')
    verdict = json.loads(raw, object_pairs_hook=unique_object, parse_constant=reject_constant)
    fields = {'valid', 'level', 'milestone', 'score', 'records_version', 'message', 'instances'}
    require(isinstance(verdict, dict) and verdict.keys() == fields, 'wrong verdict schema')
    require(verdict['valid'] is True and verdict['level'] == 'A' and verdict['milestone'] == 'L3'
            and verdict['records_version'] == '6f700c843a36', 'wrong verdict or records version')
    require(isinstance(verdict['instances'], dict) and verdict['instances'].keys() == RECORDS.keys(),
            'wrong verdict instance set')
    return data, verdict


def coordinate(token):
    require(isinstance(token, str) and 0 < len(token) <= 100, 'invalid coordinate type or length')
    text = token.strip()
    require(text and all(char in '0123456789+-./eE' for char in text), 'invalid coordinate')
    if 'e' in text.lower():
        require(abs(int(text.lower().partition('e')[2])) <= 50, 'coordinate exponent out of range')
    return Fraction(text)


def normalize(row, label):
    require(isinstance(row, list) and len(row) == 3, f'{label}: expected a triple')
    values = [coordinate(token) for token in row]
    denominator = math.lcm(*(value.denominator for value in values))
    vector = [int(value * denominator) for value in values]
    norm2 = sum(value * value for value in vector)
    require(norm2 > 0, f'{label}: zero vector')
    require(abs(norm2 - denominator**2) * 10**15 <= denominator**2, f'{label}: off unit sphere')
    grid = []
    for value in vector:
        magnitude = math.isqrt((SCALE * value)**2 // norm2)
        require(value == 0 or magnitude / SCALE == (magnitude + 1) / SCALE,
                f'{label}: ambiguous binary64 rounding')
        grid.append(-magnitude if value < 0 else magnitude)
    return tuple(grid)


def enclose(points):
    lower = upper = 0
    nearest = 3 * SCALE
    square = SCALE * SCALE
    for index, (left, middle, right) in enumerate(points):
        for first, second, third in points[:index]:
            diff_x, diff_y, diff_z = left - first, middle - second, right - third
            distance = math.isqrt(diff_x * diff_x + diff_y * diff_y + diff_z * diff_z)
            if distance < nearest:
                require(distance > 4, 'coincident or unresolved points')
                nearest = distance
            lower += square // (distance + 5)
            upper += (square - 1) // (distance - 4) + 1
    return lower, upper, nearest


def binary_sum(grid):
    points = [tuple(value / SCALE for value in point) for point in grid]
    rows, errors = [], []
    largest = 0.0
    for index, (left, middle, right) in enumerate(points[:-1]):
        terms = []
        for first, second, third in points[index + 1:]:
            diff_x, diff_y, diff_z = left - first, middle - second, right - third
            terms.append(1.0 / math.sqrt(diff_x * diff_x + diff_y * diff_y + diff_z * diff_z))
        rows.append(math.fsum(terms))
        errors.append(math.fsum(2 * POINT_ERROR * term * term for term in terms))
        largest = max(largest, max(terms))
    require(2 * POINT_ERROR * largest <= 1e-7, 'insufficient separation')
    groups = min(8, len(points) // 200)

    def grouped_sum(values):
        return math.fsum(math.fsum(values[start::groups]) for start in range(groups))

    energy = grouped_sum(rows)
    bound = (1 + 1e-6) * (10 * ROUND_OFF * energy + grouped_sum(errors))
    return energy, bound, 1 / largest


def status(gain):
    if gain > TOLERANCE:
        return 'beat'
    return 'match' if gain >= -TOLERANCE else 'below'


def instance_score(gain, target, baseline_gap):
    if gain > TOLERANCE:
        ratio = math.log(gain / TOLERANCE) / math.log(target / TOLERANCE)
        return 30 + 70 * min(1.0, 0.25 + 0.75 * ratio)
    if gain >= -TOLERANCE:
        return 30.0
    ratio = math.log(-gain / TOLERANCE) / math.log(baseline_gap / TOLERANCE)
    return 30 * max(0.0, 1 - ratio)


def floor4(value):
    return math.floor(value * 10000 + 1e-9) / 10000


def fixed(integer):
    whole, fraction = divmod(integer, SCALE)
    return f'{whole}.{fraction:0{DIGITS}d}'


def verify_instance(key, rows, saved):
    grid = [normalize(row, f'N={key} point {index}') for index, row in enumerate(rows)]
    lower, upper, nearest = enclose(grid)
    energy, bound, minimum = binary_sum(grid)
    low = Fraction(energy) - Fraction(bound)
    high = Fraction(energy) + Fraction(bound)
    require(low <= Fraction(lower, SCALE) <= Fraction(upper, SCALE) <= high,
            f'N={key}: energy enclosure outside binary64 bounds')
    minimum_text = f'{minimum:.6f}'
    require(f'{(nearest - 4) / SCALE:.6f}' == minimum_text == f'{(nearest + 5) / SCALE:.6f}',
            f'N={key}: minimum distance mismatch')
    record, target, baseline = map(Fraction, RECORDS[key])
    gain = record - high
    result = status(gain)
    require(status(record - Fraction(upper, SCALE)) == result == status(record - Fraction(lower, SCALE)),
            f'N={key}: classification mismatch')
    score = instance_score(gain, target, baseline - record)
    computed = {
        'energy': f'{energy:.10f}', 'energy_hi': f'{float(high):.10f}', 'err_bound': f'{bound:.3e}',
        'record': RECORDS[key][0], 'gain_vs_record': f'{float(gain):.6e}', 'status': result,
        'score': floor4(score), 'min_dist': minimum_text,
    }
    require(computed == saved, f'N={key}: verdict mismatch, computed {computed}')
    print(f'N={key}: [{fixed(lower)}, {fixed(upper)}]  E_hi={computed["energy_hi"]}  '
          f'min_dist={minimum_text}  {result}  score={computed["score"]}')
    return score, result


def main():
    check_hashes()
    data, verdict = read_inputs()
    scores, results = [], {}
    for key in RECORDS:
        score, results[key] = verify_instance(key, data[key], verdict['instances'][key])
        scores.append(score)
    require({key for key in results if results[key] == 'beat'} == {'532', '2832'}, 'wrong beats')
    require({key for key in results if results[key] == 'match'} == {'972'}, 'wrong matches')
    total = floor4(sum(scores) / len(RECORDS))
    require(total == verdict['score'] == 27.2763, 'wrong total score')
    print(f'Verified 10/10: level A, milestone L3, score {total}; beat 532, 2832; match 972.')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, ArithmeticError, RecursionError) as error:
        raise SystemExit(f'Verification failed: {error}') from error
