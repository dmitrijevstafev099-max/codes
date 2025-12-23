from collections import Counter
from fractions import Fraction
import heapq, itertools
import math
from decimal import Decimal, getcontext


def frac_to_dec_str(x: Fraction, digits: int = 40) -> str:
    getcontext().prec = digits + 10
    d = Decimal(x.numerator) / Decimal(x.denominator)
    s = format(d, 'f')
    if '.' in s:
        a, b = s.split('.', 1)
        b = (b + '0' * digits)[:digits]
        return f"{a}.{b}"
    return s

def entropy_bits(freq: Counter) -> float:
    n = sum(freq.values())
    H = 0.0
    for f in freq.values():
        p = f / n
        H -= p * math.log2(p)
    return H

def avg_len_from_code(freq: Counter, code: dict) -> float:
    n = sum(freq.values())
    return sum(freq[ch] * len(code[ch]) for ch in freq) / n



def uniform_encode(data: str):
    if not data:
        return "", {}, 0, []

    freq = Counter(data)
    syms = sorted(freq)  
    m = math.ceil(math.log2(len(syms)))
    if m == 0:
        m = 1

    codebook = {s: format(i, f"0{m}b") for i, s in enumerate(syms)}
    bits = "".join(codebook[ch] for ch in data)
    return bits, codebook, m, syms

def uniform_decode(bits: str, codebook: dict, m: int):
    if not bits:
        return ""
    if m <= 0:
        raise ValueError("Некорректная длина кода m.")
    if len(bits) % m != 0:
        raise ValueError(f"Длина битовой строки {len(bits)} не кратна m={m}.")

    rev = {v: k for k, v in codebook.items()}
    out = []
    for i in range(0, len(bits), m):
        chunk = bits[i:i+m]
        if chunk not in rev:
            raise ValueError(f"Неизвестный блок {chunk}.")
        out.append(rev[chunk])
    return "".join(out)


def arith_model(data: str):
    n = len(data)
    freq = Counter(data)
    syms = sorted(freq)  
    cum_lo, cum_hi = {}, {}
    c = Fraction(0, 1)
    for s in syms:
        p = Fraction(freq[s], n)
        cum_lo[s] = c
        c += p
        cum_hi[s] = c
    return cum_lo, cum_hi, syms, n

def arithmetic_encode_with_steps(data: str):
    cum_lo, cum_hi, syms, n = arith_model(data)
    lo, hi = Fraction(0), Fraction(1)
    steps = []  
    for i, ch in enumerate(data, start=1):
        r = hi - lo
        new_hi = lo + r * cum_hi[ch]
        new_lo = lo + r * cum_lo[ch]
        lo, hi = new_lo, new_hi
        steps.append((i, ch, lo, hi))
    code = (lo + hi) / 2
    model = (cum_lo, cum_hi, syms, n)
    return code, model, steps, lo, hi

def arithmetic_decode(code: Fraction, model):
    cum_lo, cum_hi, syms, n = model
    lo, hi = Fraction(0), Fraction(1)
    out = []
    for _ in range(n):
        r = hi - lo
        x = (code - lo) / r
        for s in syms:
            if cum_lo[s] <= x < cum_hi[s]:
                out.append(s)
                hi = lo + r * cum_hi[s]
                lo = lo + r * cum_lo[s]
                print(lo, hi)
                break
        else:
            raise ValueError("Код вне диапазона.")
    return "".join(out)

def binary_code_from_interval(lo: Fraction, hi: Fraction, max_bits: int = 5000):
    for m in range(1, max_bits + 1):
        pow2m = 1 << m
        k = (lo.numerator * pow2m + lo.denominator - 1) // lo.denominator
        left = Fraction(k, pow2m)
        right = Fraction(k + 1, pow2m)
        if left >= lo and right <= hi:
            bits = format(k, f"0{m}b")  
            return bits, m, k, left
    raise RuntimeError("Не удалось подобрать двоичный код для интервала (увеличьте max_bits).")



def huffman_tree(freq: Counter):
    heap, cnt = [], itertools.count()
    for sym, f in freq.items():
        heapq.heappush(heap, (f, next(cnt), sym))
    if not heap:
        return None
    if len(heap) == 1:
        return heap[0][2]
    while len(heap) > 1:
        f1, _, a = heapq.heappop(heap)
        f2, _, b = heapq.heappop(heap)
        heapq.heappush(heap, (f1 + f2, next(cnt), (a, b)))
    return heap[0][2]

def huffman_codes(tree, pref="", out=None):
    out = {} if out is None else out
    if isinstance(tree, str):
        out[tree] = pref or "0"
    else:
        l, r = tree
        huffman_codes(l, pref + "0", out)
        huffman_codes(r, pref + "1", out)
    return out

def huffman_encode(data: str):
    if not data:
        return "", None, {}
    tree = huffman_tree(Counter(data))
    code = huffman_codes(tree)
    return "".join(code[ch] for ch in data), tree, code

def huffman_decode(bits: str, tree):
    if tree is None:
        return ""
    if isinstance(tree, str):
        return tree * len(bits)
    out, node = [], tree
    for b in bits:
        node = node[0] if b == "0" else node[1]
        if isinstance(node, str):
            out.append(node)
            node = tree
    return "".join(out)



def shannon_fano_codes(freq: Counter):
    items = sorted(freq.items(), key=lambda x: (-x[1], x[0]))
    codes = {s: "" for s, _ in items}

    def rec(part):
        if len(part) <= 1:
            return
        total = sum(f for _, f in part)
        acc, best_i, best_diff = 0, 1, total
        for i in range(1, len(part)):
            acc += part[i - 1][1]
            diff = abs(total - 2 * acc)
            if diff < best_diff:
                best_diff, best_i = diff, i
        L, R = part[:best_i], part[best_i:]
        for s, _ in L:
            codes[s] += "0"
        for s, _ in R:
            codes[s] += "1"
        rec(L)
        rec(R)

    if len(items) == 1:
        codes[items[0][0]] = "0"
        return codes

    rec(items)
    return codes

def shannon_fano_encode(data: str):
    if not data:
        return "", {}
    code = shannon_fano_codes(Counter(data))
    return "".join(code[ch] for ch in data), code

def shannon_fano_decode(bits: str, code: dict):
    rev = {v: k for k, v in code.items()}
    out, buf = [], ""
    for b in bits:
        buf += b
        if buf in rev:
            out.append(rev[buf])
            buf = ""
    if buf:
        raise ValueError("Неполный хвост: не удалось декодировать.")
    return "".join(out)



def hamming74_encode_block(d4: str) -> str:
    d1, d2, d3, d4 = (int(b) for b in d4)
    p1 = d1 ^ d2 ^ d4        
    p2 = d1 ^ d3 ^ d4        
    p4 = d2 ^ d3 ^ d4         
    return f"{p1}{p2}{d1}{p4}{d2}{d3}{d4}"

def hamming74_encode(bits: str):
    if not bits:
        return "", "", 0
    pad = (-len(bits)) % 4
    padded = bits + ("0" * pad)
    out = []
    for i in range(0, len(padded), 4):
        out.append(hamming74_encode_block(padded[i:i+4]))
    return "".join(out), padded, pad



def main():
    s = input("Введите строку: ")
    if not s:
        print("Пустая строка. Завершение.")
        return

    s = s.lower()
    n = len(s)
    freq = Counter(s)

    print("\nСтрока (lower):", s)
    print("Длина n =", n)
    print("Алфавит |Σ| =", len(freq))
    print("\nЧастоты:")
    for ch, f in sorted(freq.items(), key=lambda x: (-x[1], x[0])):
        print(f"  {repr(ch)}: {f}")

    H = entropy_bits(freq)
    print("\n[Entropy]")
    print(f"H = {H:.10f} бит/символ")
    print(f"n*H = {n*H:.10f} бит")

    ub, ucode, m_u, syms_u = uniform_encode(s)
    print("\n[Uniform fixed-length]")
    print("m =", m_u, "бит/символ")
    print("Средняя длина L̄ =", float(m_u))
    print("Коды (символ -> код):")
    for ch in syms_u:
        print(f"  {repr(ch)} -> {ucode[ch]}")
    print("Длина битстроки =", len(ub), "бит")
    print("decoded OK =", (uniform_decode(ub, ucode, m_u) == s))

    ac, model, steps, final_lo, final_hi = arithmetic_encode_with_steps(s)
    decoded_ac = arithmetic_decode(ac, model)
    print("\n[Arithmetic]")
    print("code (Fraction) =", ac)
    print("decoded OK =", (decoded_ac == s))

    print("\nТаблица отрезков [L_i, R_i) (десятичная печать):")
    print(" i  ch   L_i                                         R_i")
    for i, ch, lo, hi in steps:
        print(f"{i:2d}  {ch}  {frac_to_dec_str(lo, 40)}  {frac_to_dec_str(hi, 40)}")

    print("\nФинальный интервал:")
    print("L =", frac_to_dec_str(final_lo, 60))
    print("R =", frac_to_dec_str(final_hi, 60))

    ar_bits, ar_m, ar_k, ar_code_frac = binary_code_from_interval(final_lo, final_hi)
    print("\nДвоичный код для интервала (0.<bits>):")
    print("m =", ar_m, "бит")
    print("bits =", ar_bits)
    print("Длина =", len(ar_bits), "бит")
    print("Средняя длина L̄_AC =", len(ar_bits) / n)

    decoded_ar_bits = arithmetic_decode(ar_code_frac, model)
    print("decoded(from binary-fraction) OK =", (decoded_ar_bits == s))

    hb, ht, hcode = huffman_encode(s)
    Lh = avg_len_from_code(freq, hcode)
    print("\n[Huffman]")
    print("Средняя длина L̄_H =", Lh)
    print("Длина битстроки =", len(hb), "бит")
    print("Коды:", hcode)
    print("decoded OK =", (huffman_decode(hb, ht) == s))

    sb, scode = shannon_fano_encode(s)
    Lsf = avg_len_from_code(freq, scode)
    print("\n[Shannon–Fano]")
    print("Средняя длина L̄_SF =", Lsf)
    print("Длина битстроки =", len(sb), "бит")
    print("Коды:", scode)
    print("decoded OK =", (shannon_fano_decode(sb, scode) == s))

    print("\n[Compare L̄ and H]")
    print(f"H           = {H:.10f}")
    print(f"L̄_uniform   = {float(m_u):.10f}")
    print(f"L̄_huffman   = {Lh:.10f}")
    print(f"L̄_shannonF  = {Lsf:.10f}")
    print(f"L̄_arithmetic= {(len(ar_bits)/n):.10f}")

    ham_bits, padded_bits, pad0 = hamming74_encode(ar_bits)
    print("\n[Hamming (7,4) for arithmetic binary result]")
    print("Исходные арифм. биты:", len(ar_bits))
    print("Добивка нулями до кратности 4:", pad0, "бит")
    print("После добивки:", len(padded_bits), "бит")
    print("После Хэмминга:", len(ham_bits), "бит")
    print("Rate nominal = 4/7 =", 4/7)
    print("Rate effective (без учёта добивки) =", len(ar_bits)/len(ham_bits))
    print("Rate effective (с учётом добивки)   =", len(padded_bits)/len(ham_bits))
    print("Hamming bits =", ham_bits)


if __name__ == "__main__":
    main()
