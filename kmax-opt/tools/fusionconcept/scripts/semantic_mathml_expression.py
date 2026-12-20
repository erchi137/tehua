"""Translate an unambiguous subset of Presentation MathML into an AST proposal.

Parsing is not symbol binding, domain inference, source selection or validation.
Unsupported notation is rejected with its reason instead of being guessed.
"""
import math
import xml.etree.ElementTree as ET


def local(node):
    return node.tag.rsplit('}', 1)[-1]


def text(node):
    return ''.join(node.itertext()).strip()


def identifier(node):
    kind = local(node)
    children = list(node)
    if kind in ('math', 'mrow', 'mstyle') and len(children) == 1:
        return identifier(children[0])
    if kind in ('mi', 'mtext') and text(node):
        return text(node)
    if kind == 'msub' and len(children) == 2:
        return identifier(children[0]) + '_' + identifier(children[1])
    if kind == 'mn' and text(node):
        return text(node)
    raise ValueError('not an atomic identifier: ' + kind)


def symbol(name):
    return {'op': 'symbol', 'name': name}


def constant(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError('nonfinite MathML number')
    return {'op': 'constant', 'value': value, 'unit': '1'}


def op(name, *args):
    return {'op': name, 'args': list(args)}


def sequence(nodes, *, textbook=False):
    nodes = [x for x in nodes if local(x) != 'mspace' and not (local(x) == 'mo' and not text(x))]
    index = 0

    def parse(minimum=0):
        nonlocal index
        if index >= len(nodes):
            raise ValueError('missing operand')
        n = nodes[index]
        if local(n) == 'mo' and text(n) in ('-', '−'):
            index += 1
            left = op('negate', parse(30))
        elif local(n) == 'mo' and text(n) in ('(', '['):
            index += 1
            left = parse(0)
            if index >= len(nodes) or local(nodes[index]) != 'mo' or text(nodes[index]) not in (')', ']'):
                raise ValueError('unclosed parenthesis')
            index += 1
        else:
            index += 1
            left = expression(n, textbook=textbook)
            if textbook and index < len(nodes):
                suffix = list(nodes[index])
                if (local(nodes[index]) == 'msup' and len(suffix) == 2
                        and local(suffix[0]) == 'mrow' and not len(suffix[0])
                        and local(suffix[1]) == 'mn'):
                    left = {'op': 'power', 'args': [left], 'exponent': constant(text(suffix[1]))['value']}
                    index += 1
        while index < len(nodes):
            nxt = nodes[index]
            implicit = local(nxt) != 'mo'
            if implicit and not (textbook and local(nxt) in ('mi', 'msub', 'msup', 'mrow', 'mfrac')):
                raise ValueError('implicit multiplication or function application is ambiguous')
            token = '*' if implicit else text(nxt)
            if token in (')', ']'):
                break
            table = {'+': (10, 'add'), '-': (10, 'subtract'), '−': (10, 'subtract'),
                     '*': (20, 'multiply'), '×': (20, 'multiply'), '·': (20, 'multiply'),
                     '⋅': (20, 'multiply'), '/': (20, 'divide')}
            if token not in table:
                raise ValueError('unsupported MathML operator ' + repr(token))
            prec, name = table[token]
            if prec < minimum:
                break
            if not implicit:
                index += 1
            left = op(name, left, parse(prec + 1))
        return left

    result = parse()
    if index != len(nodes):
        raise ValueError('unexpected remaining MathML tokens')
    return result


def expression(node, *, textbook=False):
    kind, children = local(node), list(node)
    if kind in ('math', 'mrow', 'mstyle', 'mfenced'):
        return sequence(children, textbook=textbook)
    if kind in ('mi', 'msub'):
        return symbol(identifier(node))
    if kind == 'mn':
        literal = constant(text(node))
        # A normalized reference may explicitly attach the documented unit.
        # The Julia compiler checks it with the ordinary SI type system.
        if 'data-unit' in node.attrib:
            unit = node.attrib['data-unit'].strip()
            if not unit:
                raise ValueError('empty declared unit on reference number')
            literal['unit'] = unit
        return literal
    if kind == 'mfrac' and len(children) == 2:
        return op('divide', *(expression(x, textbook=textbook) for x in children))
    if kind == 'msup' and len(children) == 2 and local(children[1]) == 'mn':
        power = constant(text(children[1]))['value']
        return {'op': 'power', 'args': [expression(children[0], textbook=textbook)], 'exponent': power}
    raise ValueError('unsupported MathML element ' + kind)


def parse_equation(markup, *, textbook=False):
    root = ET.fromstring(markup)
    if local(root) != 'math':
        raise ValueError('not MathML')
    while len(root) == 1 and local(root[0]) in ('mrow', 'mstyle'):
        root = root[0]
    children = list(root)
    equals = [i for i, child in enumerate(children) if local(child) == 'mo' and text(child) == '=']
    if len(equals) != 1:
        raise ValueError('requires one explicit equality')
    idx = equals[0]
    if idx != 1:
        raise ValueError('left side is not a single subject')
    subject = identifier(children[0])
    rhs = children[idx+1:]
    if textbook and rhs and local(rhs[-1]) == 'mo' and text(rhs[-1]) in (',', '.'):
        rhs = rhs[:-1]
    expr = sequence(rhs, textbook=textbook)
    symbols = set()

    def visit(node):
        if node['op'] == 'symbol':
            symbols.add(node['name'])
        for arg in node.get('args', []):
            visit(arg)
    visit(expr)
    return {'subject': subject, 'expression': expr, 'symbols': sorted(symbols),
            'status': 'unbound_proposal'}


def bind_symbols(tree, bindings):
    """Bind only explicitly supplied symbol-to-port mappings."""
    if tree['op'] == 'symbol':
        name = tree['name']
        if name not in bindings:
            raise ValueError('symbol has no explicit contract binding: ' + name)
        binding = bindings[name]
        return dict(binding) if isinstance(binding, dict) else {'op': 'input', 'name': binding}
    result = dict(tree)
    if 'args' in result:
        result['args'] = [bind_symbols(x, bindings) for x in result['args']]
    return result
