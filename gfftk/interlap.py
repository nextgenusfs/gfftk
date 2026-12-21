"""
`InterLap` does fast interval overlap testing with a simple python data
structure.

It works well on the types of querying done in genomic datasets where we have
10's of thousands of intervals and we check for overlap millions of times. It
is very simple and has no dependencies.

It takes tuples or lists where the first 2 elements are start, end and the
remaining elements can be anything.

>>> from interlap import InterLap
>>> inter = InterLap()

Here create 10K random intervals:

>>> import random
>>> sites = random.sample(range(22, 100000000, 12), 50000)
>>> ranges = [(i, i + random.randint(2000, 20000)) for i in sites]

Add them to the interval tree (this takes < 0.5 seconds):

>>> inter.update(ranges)

We can also add one at a time:

>>> inter.add((20, 22, {'info': 'hi'}))

Now do overlap testing:

>>> [20, 21] in inter
True

>>> next(inter.find((21, 21)))
(20, 22, {'info': 'hi'})

>>> inter.add((2, 3, {'info': 'hello'}))

*NOTE*: below shows how edge-cases are handled.

>>> list(inter.find((2, 2)))
[(2, 3, {'info': 'hello'})]
>>> list(inter.find((3, 3)))
[(2, 3, {'info': 'hello'})]

Test every item in the InterLap. These 50K queries take < 0.5 seconds:

>>> for s, e in ranges:
...     assert (s, e) in inter

>>> for i, se in enumerate(inter):
...     if i > 10: break
...     assert se[0] < se[1]
...

>>> list(inter.closest((2, 2)))
[(2, 3, {'info': 'hello'})]

>>> list(inter.closest((2, 21)))
[(2, 3, {'info': 'hello'}), (20, 22, {'info': 'hi'})]

>>> list(inter.closest((2, 21)))
[(2, 3, {'info': 'hello'}), (20, 22, {'info': 'hi'})]

>>> list(inter.closest((11, 12)))
[(2, 3, {'info': 'hello'}), (20, 22, {'info': 'hi'})]

>>> for i in range(10):
...     inter.add((20, 21))
>>> len(list(inter.closest((10, 13))))
12

>>> for i in range(10):
...     inter.add((18, 21))
>>> len(list(inter.closest((10, 13))))
10

>>> for i in range(10):
...     inter.add((5, 5))
>>> len(list(inter.closest((10, 13))))
20

>>> for i in range(10):
...     inter.add((3, 5))
>>> len(list(inter.closest((10, 13))))
30

>>> inter.add((9, 9))
>>> list(inter.closest((10, 13)))
[(9, 9)]

"""

from itertools import groupby
from numbers import Integral
from operator import itemgetter

__all__ = ["InterLap"]

__version__ = "0.2.6"

int_types = (int, Integral)

######################################


def binsearch_left_start(intervals, x, lo, hi):
    while lo < hi:
        mid = (lo + hi) // 2
        f = intervals[mid]
        if f[0] < x:
            lo = mid + 1
        else:
            hi = mid
    return lo


# like python's bisect_right find the _highest_ index where the value x
# could be inserted to maintain order in the list intervals


def binsearch_right_end(intervals, x, lo, hi):
    while lo < hi:
        mid = (lo + hi) // 2
        f = intervals[mid]
        if x < f[0]:
            hi = mid
        else:
            lo = mid + 1
    return lo


class InterLap(object):
    """Create an Interlap object. (See module docstring)."""

    def __init__(self, ranges=()):
        """The ranges are tuples of (start, end, *whatever)."""
        ranges_list = list(ranges)
        self._iset = sorted(ranges_list, key=itemgetter(0, 1))
        self._maxlen = max((r[1] - r[0] + 1 for r in self._iset), default=0)

    def add(self, ranges):
        r"""Add a single (or many) [start, end, \*] item to the tree."""
        if not isinstance(ranges, (list, tuple)):
            ranges = list(ranges)
        if not ranges:
            return
        if isinstance(ranges[0], int_types):
            ranges = [ranges]
        else:
            ranges = list(ranges)
            if not ranges:
                return
        iset = self._iset
        self._maxlen = max(self._maxlen, max(r[1] - r[0] + 1 for r in ranges))

        if len(ranges) > 30 or len(iset) < len(ranges):
            iset.extend(ranges)
            iset.sort(key=itemgetter(0, 1))
        else:
            for o in ranges:
                iset.insert(binsearch_left_start(iset, o[0], 0, len(iset)), o)

    update = add

    def __len__(self):
        """Return number of intervals."""
        return len(self._iset)

    def find(self, other):
        """Return an interable of elements that overlap other in the tree."""
        iset = self._iset
        left_idx = binsearch_left_start(iset, other[0] - self._maxlen, 0, len(iset))
        right_idx = binsearch_right_end(iset, other[1], 0, len(iset))
        iopts = iset[left_idx:right_idx]
        iiter = (s for s in iopts if s[0] <= other[1] and s[1] >= other[0])
        for o in iiter:
            yield o

    def closest(self, other):
        iset = self._iset
        n = len(iset)
        if n == 0:
            return
        left_idx = binsearch_left_start(iset, other[0] - self._maxlen, 0, n)
        right_idx = binsearch_right_end(iset, other[1], 0, n)
        left_idx = max(0, min(left_idx - 1, n - 1))
        right_idx = min(n, max(right_idx + 2, left_idx + 1))

        while right_idx < n and iset[right_idx - 1][0] == iset[right_idx][0]:
            right_idx += 1

        while left_idx > 0 and left_idx + 1 < n and iset[left_idx][1] == iset[left_idx + 1][1]:
            left_idx -= 1
        iopts = iset[left_idx:right_idx]
        ovls = [s for s in iopts if s[0] <= other[1] and s[1] >= other[0]]
        if ovls:
            for o in ovls:
                yield o
        else:
            # Ensure nearest upstream/downstream intervals are included even when far away
            candidates = list(iopts)
            if not candidates:
                candidates = [iset[min(left_idx, n - 1)]]
            # If the nearest candidate is strictly to the left of other, also scan left for
            # any longer upstream interval ending closer to other[0]
            if left_idx > 0 and iset[left_idx - 1][1] >= other[0] - self._maxlen:
                candidates.append(iset[left_idx - 1])
            scored = sorted(
                [(min(abs(i[0] - other[1]), abs(other[0] - i[1])), i) for i in candidates],
                key=itemgetter(0),
            )
            for _, g in groupby(scored, itemgetter(0)):
                # only yield the closest intervals
                for _, ival in g:
                    yield ival
                break

    def __contains__(self, other):
        """Indicate whether `other` overlaps any elements in the tree."""
        iset = self._iset
        left_idx = binsearch_left_start(iset, other[0] - self._maxlen, 0, len(iset))
        # since often the found interval will overlap, we short cut that
        # case of speed.
        max_search = 8
        if left_idx == len(iset):
            return False
        for left in iset[left_idx : left_idx + max_search]:
            if left[1] >= other[0] and left[0] <= other[1]:
                return True
            if left[0] > other[1]:
                return False

        right_idx = binsearch_right_end(iset, other[1], 0, len(iset))
        return any(
            s[0] <= other[1] and s[1] >= other[0] for s in iset[left_idx + max_search : right_idx]
        )

    def __iter__(self):
        return iter(self._iset)


def overlaps(s1, e1, s2, e2):
    """
    >>> overlaps(2, 4, 3, 5)
    True
    >>> overlaps(2, 4, 4, 5)
    False
    >>> overlaps(2, 200, 3, 5)
    True
    >>> overlaps(3, 5, 2, 200)
    True
    >>> overlaps (3, 5, 5, 6)
    False
    >>> overlaps (5, 6, 3, 5)
    False
    >>> overlaps(2, 4, 2, 4)
    True
    """
    return not (e1 <= s2 or s1 >= e2)


def reduce(args):
    """
    >>> reduce([(2, 4), (4, 9)])
    [(2, 4), (4, 9)]

    >>> reduce([(2, 6), (4, 10)])
    [(2, 10)]
    """
    if len(args) < 2:
        return list(args)
    sorted_args = sorted(args)
    ret = [sorted_args[0]]
    for next_i, (_, e) in enumerate(sorted_args, start=1):
        if next_i == len(sorted_args):
            ret[-1] = ret[-1][0], max(ret[-1][1], e)
            break

        ns, ne = sorted_args[next_i]
        if e > ns or ret[-1][1] > ns:
            ret[-1] = ret[-1][0], max(e, ne, ret[-1][1])
        else:
            ret.append((ns, ne))
    return ret


class Interval(object):
    """
    >>> i = Interval([(2, 10), (8, 20), (30, 40)])
    >>> i
    Interval([(2, 20), (30, 40)])

    >>> i.add([(20, 22)])
    >>> i
    Interval([(2, 20), (20, 22), (30, 40)])

    >>> i.add([(10, 31)])
    >>> i
    Interval([(2, 40)])

    >>> i.add([(55, 65), (65, 75), (75, 85), (85, 95), (95, 100)])
    >>> i
    Interval([(2, 40), (55, 65), (65, 75), (75, 85), (85, 95), (95, 100)])

    >>> i.add([(1, 95)])
    >>> i
    Interval([(1, 95), (95, 100)])

    >>> i.add(Interval([(90, 100)]))
    >>> i
    Interval([(1, 100)])

    >>> Interval()
    Interval([])

    """

    __slots__ = ("_vals", "_fixed")

    def __init__(self, args=None):
        self._vals = []
        if args is None:
            return
        assert isinstance(args, list)
        if len(args) > 0:
            assert isinstance(args[0], tuple), args
            assert isinstance(args[0][0], int)
            self._vals = reduce(args)

    def _as_tuples(self, args):
        vals = []
        if isinstance(args, Interval):
            vals.extend(args._vals)
        else:
            for a in args:
                if isinstance(a, Interval):
                    vals.extend(a._vals)
                else:
                    vals.append(a)
        return vals

    def add(self, args):
        self._vals = reduce(self._vals + self._as_tuples(args))

    def __repr__(self):
        return "%s(%r)" % (self.__class__.__name__, self._vals)


if __name__ == "__main__":
    import time

    t0 = time.time()
    import doctest

    print((doctest.testmod(verbose=0, optionflags=doctest.REPORT_ONLY_FIRST_FAILURE)))
    print((time.time() - t0))
