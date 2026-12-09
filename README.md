# Huffman Coding for Data Compression (C++17)

A from-scratch implementation of Huffman coding in C++ (`huffman.cpp`). It
compresses and decompresses any file (text or binary) and reports how close the
result is to the theoretical optimum.

> **Author / course / date:** _fill in_

---

## 1. Contributions

What this project implements, in the order it was built:

1. **Frequency analysis** with a fixed 256-entry counter array (O(n), no hashing).
2. **Huffman tree construction** using `std::priority_queue` as a min-heap, with a deterministic tie-breaking rule so the compressor and decompressor always build the identical tree.
3. **Memory-safe node ownership** through a `std::deque<Node>` arena (no manual `new`/`delete`, no leaks, stable pointers).
4. **Code generation** by a depth-first walk of the tree (left edge = `0`, right edge = `1`).
5. **Bit-level output**: codes packed MSB-first into bytes, last byte zero-padded; the decoder stops after the stored original length, so padding is never misread.
6. **A binary file format** (section 5) with a magic number, so foreign files are rejected.
7. **Decoder** that rebuilds the tree from the stored frequency table and walks it bit by bit.
8. **Edge-case handling**: empty input, a single distinct symbol (given a 1-bit code instead of a 0-bit code), truncated or corrupt files.
9. **Efficiency report**: Shannon entropy, average code length, payload ratio, total ratio, and an automatic round-trip check on every demo run.
10. **Command-line interface**: `demo`, `compress`, `decompress`.

---

## 2. Build and run

Requires any C++17 compiler (g++, clang++, MinGW).

```bash
g++ -std=c++17 -O2 -Wall -Wextra -o huffman huffman.cpp
```

```bash
./huffman                              # demo on a built-in sentence
./huffman demo "any text"              # demo on your own text
./huffman analyze "AAAAABBC"           # Part 6: complexity and efficiency analysis
./huffman compress   input.txt out.huf # compress a file
./huffman decompress out.huf back.txt  # decompress a file
```

On Windows PowerShell use `.\huffman.exe`. Verify a round trip with
`fc.exe /b input.txt back.txt` (Windows) or `cmp input.txt back.txt`
(Linux/macOS).

---

## 3. How the algorithm works

1. Count how often each byte value occurs.
2. Make one leaf node per used byte value and put all leaves in a min-heap keyed by frequency.
3. Repeat until one node remains: remove the two lowest-frequency nodes, create a parent whose frequency is their sum, and insert the parent.
4. Walk the finished tree. Going left appends `0`, going right appends `1`. The path to a leaf is that symbol's code.
5. Replace each input byte with its code and pack the bits into bytes.

Every symbol sits at a leaf, so no code is a prefix of another and the bit
stream can be decoded without separators. Frequent symbols end up near the root
(short codes); rare symbols end up deep (long codes).

**Decoding:** rebuild the same tree from the stored frequencies, start at the
root, follow `0` = left / `1` = right for each bit, and when a leaf is reached
output its symbol and return to the root. Stop after the original number of
bytes has been produced.

---

## 4. Design decisions

### Data structures

| Choice | Why | Alternatives considered |
| --- | --- | --- |
| `std::array<uint64_t, 256>` for frequencies | Alphabet is fixed and tiny; O(1) increment, no hashing, cache-friendly | `unordered_map` (slower; only useful for huge alphabets such as words) |
| `std::priority_queue` as a **min-heap** | The algorithm only needs "extract smallest" and "insert": O(log k) each, so building the tree is O(k log k) | Sorted array/list (O(k) per insert); two-queue method (O(k) but needs pre-sorted input and is harder to read) |
| Custom comparator `NodeGreater` | The STL heap is a max-heap by default; reversing the comparison gives a min-heap | `std::greater` on a wrapper type |
| Tie-break on creation order (`order` field) | Equal frequencies could otherwise yield different trees; if encoder and decoder disagree, decoding produces garbage | Storing the tree itself in the file (larger) |
| `std::deque<Node>` arena | `push_back` never invalidates references, so the raw `Node*` in the heap stay valid; automatic cleanup | `unique_ptr` per node (cannot move out of `priority_queue::top()`); `vector<Node>` (reallocation invalidates pointers) |
| Code table as `std::array<std::string, 256>` | Simple and readable for learning; direct lookup by byte value | Integer code + length (faster, less readable) |
| Store the frequency table in the header | The decoder can rebuild the identical tree from it | Store the tree shape or only code lengths |

### Complexity

Let n = input bytes, k = distinct byte values (k <= 256).

| Phase | Time | Extra space |
| --- | --- | --- |
| Count frequencies | O(n) | O(1) (256 counters) |
| Create leaves and insert into heap | O(k log k) | O(k) |
| Build tree | O(k log k) | O(k) |
| Assign codes | O(k) | O(k) |
| Encode | O(n + L), where L is encoded bit length | O(output) |
| Decode | O(output bits), one bit per step | O(output) |

Since k is bounded by 256, the tree phases are effectively constant; total
running time is dominated by the O(n) passes over the data.

---

## 5. Compressed file format (`HUF1`)

```
offset  size  field
0       4     magic "HUF1"
4       8     original size in bytes (little-endian)
12      2     number of distinct symbols k
14      5*k   k entries: symbol (1 byte) + frequency (4 bytes, little-endian)
14+5k   ...   packed code bits, MSB first, last byte zero-padded
```

Header size = 14 + 5k bytes. Frequencies are limited to 32 bits (inputs of
4 GB or more per symbol are rejected with an error).

---

## 6. Compression efficiency

Run `./huffman analyze "AAAAABBC"` to print the Part 6 analysis: input size,
distinct symbols, encoded payload length, complexity, payload-only compression
ratio and space saving, and the same metrics including the HUF1 header.

Compression ratio is compressed size divided by original size. Space saving is
`(original size - compressed size) / original size * 100%`. The analysis
reports payload-only figures separately from total file size because the
frequency-table header can outweigh payload savings on small inputs.

For `AAAAABBC`, the original is 8 bytes (64 bits) and the Huffman payload is
11 bits. Payload-only compression ratio is `11 / 64 = 0.171875`, for 82.81%
space saving. The HUF1 header is 29 bytes for these three symbols, so the full
compressed file is larger than this small input.

### Theory

Shannon entropy `H = -sum p_i * log2(p_i)` is the minimum average number of
bits per symbol for coding each byte independently. Huffman coding is optimal
among prefix codes and guarantees `H <= L < H + 1`, where L is the average code
length.

### Demo results

| Input | Symbols | H (bits) | L (bits) | Payload | Header | Total |
| --- | --- | --- | --- | --- | --- | --- |
| `"this is an example of a huffman tree"` (36 bytes) | 16 | 3.714 | 3.750 | 135 bits = 17 bytes (46.9 %) | 94 bytes | 111 bytes |
| `"hello huffman"` (13 bytes) | 10 | 3.239 | 3.308 | 43 bits = 6 bytes (41.3 %) | 64 bytes | 70 bytes |

In both cases L lies between H and H + 1, as the theory guarantees.

### Measured file results

| Input | Original | Compressed | Result |
| --- | --- | --- | --- |
| Repetitive English text | 19,200 bytes | 10,809 bytes | about 56 % of original |
| Random bytes | 20,000 bytes | 21,294 bytes | grew by 6.5 % |

### Observations

* **Small inputs are dominated by the header.** For the 36-byte sentence the payload is only 17 bytes, but the frequency table costs 94 bytes, so the total (111) is larger than the original. The payload ratio (46.9 %) shows the real Huffman gain; the total ratio only becomes good once the file is a few KB or larger.
* **Random data cannot be compressed.** All byte values are about equally likely (H close to 8 bits), so Huffman gives no gain and the header makes the file larger.
* **Skewed data compresses well.** Text with an uneven letter distribution shrinks substantially.
* **Limit of the method:** Huffman codes each symbol independently with a whole number of bits. It cannot exploit repeated phrases (as LZ77 does) or fractional bit lengths (as arithmetic coding does).

---

## 7. Testing

Every `demo` run performs an automatic round-trip check (`compress` then
`decompress`, compared with the original). Also verified:

* the two demo sentences above
* empty input (`./huffman demo ""`) and a single repeated character (`./huffman demo "aaaa"`: H = 0, L = 1 bit)
* a 19 KB text file and 20 KB of random bytes, compressed, decompressed and compared byte for byte with `cmp`
* compiled with `-Wall -Wextra`: no warnings

Corrupt or foreign files are rejected with an error message (bad magic number,
truncated data, invalid tree path).

---

## 8. Known limitations

* The whole file is read into memory (no streaming).
* The header stores a full frequency table (5 bytes per symbol), which is costly for small files.
* The code table uses strings of `'0'`/`'1'`, which is clear but slower than integer codes.
* Decoding is bit by bit.
* One set of codes for the whole file (no adaptation to changing data).
* Symbols are bytes, so Unicode text is treated as raw bytes.
* Incompressible data grows slightly.

---

## 9. Files

- `huffman.cpp` — the complete C++17 program
- `README.md` — project documentation
- `input.txt` — sample text input for compression tests
- `.gitignore` — ignores compiled binaries and `.huf` test outputs

