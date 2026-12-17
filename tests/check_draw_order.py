#!/usr/bin/env python3
"""Finds random draws whose order C++ doesn't specify, in the C++ tests and examples.

C++ doesn't specify the order in which the arguments of a function call are
evaluated, so ``Eigen::Vector2d(g(rng), g(rng))`` may draw its two numbers in
either order, and compilers build different scenes from the same seed. A braced
list, ``Eigen::Vector2d{g(rng), g(rng)}``, is always evaluated left to right.

This script reports every parenthesized argument list in which two or more
arguments draw from the same generator. A draw is a call whose only argument is
a generator, a name that contains ``rng``, ``gen`` or ``engine`` (``g(rng)``,
``dist(gen)``, ``make_point(engine)``). Draws inside a braced list are fine
among themselves, but the list as a whole is one argument of the enclosing call.

Limits: it reads the text, not the C++ syntax. It doesn't see draws through
other names (a reference to the generator, a lambda that draws), unordered
operands of binary operators (``g(rng) - g(rng)``), or draws made by a function
that receives the generator together with other arguments. It doesn't parse raw
string literals or macros.

Usage: check_draw_order.py [FILE ...]
With no arguments, it checks tests/*.cpp, tests/*.hpp and examples/*.cpp.
Exits with status 1 if it finds anything.
"""

import os
import pathlib
import re
import sys

_ROOT = pathlib.Path(__file__).resolve().parent.parent
_DEFAULT_GLOBS = ('tests/*.cpp', 'tests/*.hpp', 'examples/*.cpp')

# Comments and string or character literals, removed before the search.
_NOISE = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])*\'', re.DOTALL)
_GENERATOR = re.compile(r'\s*(\w*(?:rng|gen|engine)\w*)\s*', re.IGNORECASE)
_OPEN = {'(': ')', '{': '}', '[': ']'}
_CLOSE = set(_OPEN.values())


def _strip(text):
    """Blanks out comments and literals, keeping the line breaks.

    Args:
        text: C++ source.

    Returns:
        The source with the same line numbers.
    """
    return _NOISE.sub(lambda m: re.sub(r'[^\n]', ' ', m.group()), text)


def _scan(text, start, closer, findings):
    """Checks the group that starts at ``start`` and ends at ``closer``.

    Args:
        text: Stripped C++ source.
        start: Index just after the opening bracket.
        closer: The closing bracket, or None at the top level.
        findings: List of (index, generator) to which the unordered argument lists are added.

    Returns:
        A tuple (end, draws): the index just after the closing bracket, and the
        generators drawn from in the whole group.
    """
    total = set()  # generators drawn from in the whole group
    args = [set()]  # per argument of the current clause (a for statement has three)

    def end_clause():  # checks the arguments of one clause, then starts the next one
        if closer == ')':
            seen = set()
            for draws in args:
                findings.extend((start - 1, name) for name in draws & seen)
                seen |= draws
        total.update(*args)
        args[:] = [set()]

    i = start
    while i < len(text):
        c = text[i]
        if c in _OPEN:
            end, draws = _scan(text, i + 1, _OPEN[c], findings)
            if c == '(':
                match = _GENERATOR.fullmatch(text, i + 1, end - 1)
                if match:
                    draws = draws | {match.group(1)}
            args[-1] |= draws
            i = end
            continue
        i += 1
        if c in _CLOSE and c == closer:
            break
        if c == ',':
            args.append(set())
        elif c == ';':
            end_clause()
    end_clause()
    return i, total


def check(path):
    """Finds the argument lists of one file that draw in an unspecified order.

    Args:
        path: A C++ source file.

    Returns:
        A list of messages, ``file:line: ...``.
    """
    text = _strip(path.read_text(encoding='utf-8'))
    findings = []
    _scan(text, 0, None, findings)
    messages = []
    for index, name in sorted(set(findings)):
        line = text.count('\n', 0, index) + 1
        messages.append(f'{path}:{line}: several arguments draw from {name}, in an unspecified order; '
                        f'use a braced list')
    return messages


def main(argv):
    """Checks the files given in ``argv``, or the default ones.

    Args:
        argv: Command-line arguments, without the program name.

    Returns:
        The exit status: 0 if nothing was found, 1 otherwise.
    """
    if argv:
        paths = [pathlib.Path(arg) for arg in argv]
    else:
        paths = sorted(pathlib.Path(os.path.relpath(p)) for pattern in _DEFAULT_GLOBS for p in _ROOT.glob(pattern))
    messages = [message for path in paths for message in check(path)]
    for message in messages:
        print(message)
    return 1 if messages else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
