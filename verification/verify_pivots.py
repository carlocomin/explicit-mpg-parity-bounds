"""Exact certificates and finite checks for the pivot-averaging proof."""

from fractions import Fraction as F
from itertools import product
from math import factorial


DELTA = F(9, 50)
ETA = F(13, 200)
SHARE = F(1, 2**15)
RESERVE = F(31, 40)
BASE = F(11, 4)
BRANCH = 23401
EPSILON = F(4115, 10**6)
SIGMA = F(996, 10**6)
NORMALIZER = 1 + 3 * DELTA
TILT = 4 / NORMALIZER
MASS = 1 + RESERVE * BASE / (BASE - 1)
DOMINATION = max(TILT**4, TILT**4 / (RESERVE * DELTA), BASE * TILT**5)
LOG_PLUS_LOWER = ETA - ETA**2/2 + ETA**3/3 - ETA**4/4
LOSS_UPPER = ETA + ETA**2/2 + ETA**3/(3*(1-ETA))


def check_certificate():
    log_two_upper = F(347, 500)
    assert sum(log_two_upper**j / factorial(j) for j in range(7)) > 2
    miss = (1-DELTA)**4
    assert (1-miss)*LOG_PLUS_LOWER - miss*LOSS_UPPER > EPSILON
    assert SIGMA*BRANCH / DOMINATION - LOSS_UPPER > EPSILON
    assert BRANCH*(EPSILON/2 - MASS*SHARE/(1-SHARE) - SIGMA) > MASS*(15*log_two_upper + ETA)
    alpha = 2 / NORMALIZER
    assert alpha == F(100, 77) and alpha**77 > BRANCH**2
    exponent = 2 + 5 + 4*F(77, 2)
    assert (exponent, exponent + 5*6, exponent + 5) == (161, 191, 166)
    assert alpha < 2 and BRANCH**3 > 10**13
    print("All pivot-averaging parameter inequalities and game exponents passed exactly.")


def check_profiles():
    # Three positive slots of a consistent label model. The two thresholds are
    # parent threshold zero and a pivot surplus chosen within the top band.
    masses = (F(1, 12), F(1, 4), F(2, 3))
    samples = list(product(range(3), repeat=4))
    probabilities = [masses[i]*masses[j]*masses[k]*masses[l] for i, j, k, l in samples]
    endpoints = set()
    checked = 0
    for surpluses in product(range(3), repeat=3):
        order = sorted(range(3), key=surpluses.__getitem__, reverse=True)
        if sum(masses[i] for i in order if surpluses[i] > 0) <= DELTA:
            continue
        top = [F(0)]*3
        remaining = DELTA
        for i in order:
            top[i] = min(remaining, masses[i])
            remaining -= top[i]
        child_masses = [(m + 3*v)/NORMALIZER for m, v in zip(masses, top)]
        for change in product((-1, 0, 1), repeat=3):
            at_return = [v-h for v, h in zip(surpluses, change)]
            peak = max(at_return)
            feedback = [h if h else (1 if v == peak and peak >= 0 else -1)
                        for h, v in zip(change, at_return)]
            failure = [v if score < peak else F(0) for v, score in zip(top, surpluses)]
            good = DELTA - sum(failure)
            endpoints.add((good > 0, good < DELTA))
            gains = {g: F(0) for g in (-1, 0, 1)}
            for sample, probability in zip(samples, probabilities):
                maximum = max(surpluses[i] for i in sample)
                tied = [feedback[i] for i in sample if surpluses[i] == maximum]
                if maximum == 0:
                    tied.append(0)
                gains[min(tied)] += probability
            assert gains[1] >= 1-(1-good)**4
            log_lower = gains[1]*LOG_PLUS_LOWER - gains[-1]*LOSS_UPPER
            assert log_lower + (1-good/DELTA)*SIGMA*BRANCH/DOMINATION > EPSILON
            # Maximize the pointwise density ratios over all ordered descriptors.
            max_ratio = max(c/m for c, m in zip(child_masses, masses))
            for failed, parent_mass in zip(failure, masses):
                assert failed*max_ratio**4 <= DELTA*DOMINATION*RESERVE*parent_mass
            assert sum(failure)*BASE*max_ratio**5 <= DELTA*DOMINATION
            checked += 1
    assert endpoints == {(True, False), (False, True), (True, True)}
    print(f"{checked} exact heavy-pivot profiles passed, including ties and split atoms.")


if __name__ == "__main__":
    check_certificate()
    check_profiles()
