"""Trace line 9 of Mundhra, arXiv:2504.16393v1, Algorithm 2.1 (PDF p. 6)."""


def trace(n):
    output, next_start, total = [], 0, 0
    for i in range(n):
        pointer = next_start
        positions = [pointer]
        for j in range(n):
            value = i + n * j
            while pointer < len(output) and output[pointer] <= value:
                pointer += 1
                total += 1
            positions.append(pointer)
            output.insert(pointer, value)
            if i + 1 < n and value <= i + 1:
                next_start = pointer
        print(f"  i={i}: start -> insertion positions: {positions}")
    expected = (n**3 + n - 2) // 2
    assert output == list(range(n*n)) and total == expected
    print(f"  advances at line 9 = {total}; (n^3+n-2)/2 = {expected}")


if __name__ == "__main__":
    for size in range(2, 6):
        print(f"n={size}")
        trace(size)
