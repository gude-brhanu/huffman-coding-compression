// huffman.cpp  --  Huffman coding from scratch (C++17)
//
// Build:  g++ -std=c++17 -O2 -Wall -Wextra -o huffman huffman.cpp
// Use:    ./huffman                       -> demo on a built-in sentence
//         ./huffman demo "any text"       -> demo on your own text
//         ./huffman compress   in.txt out.huf
//         ./huffman decompress out.huf back.txt

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

using Byte = unsigned char;
using Bytes = std::vector<Byte>;
using FreqTable = std::array<std::uint64_t, 256>;

// ---------------------------------------------------------------------------
// STEP 1: Count how often each byte value occurs.
// A plain array of 256 counters is O(n) and faster than a hash map,
// because the "alphabet" (all byte values) is tiny and fixed.
// ---------------------------------------------------------------------------
FreqTable countFrequencies(const Bytes& data) {
    FreqTable freq{};  // zero-initialised
    for (Byte b : data) ++freq[b];
    return freq;
}

// ---------------------------------------------------------------------------
// STEP 2: The tree node.
// Leaves hold a symbol; internal nodes only hold the combined frequency.
// `order` is a tie-breaker so that the compressor and the decompressor
// always build the *exact same* tree from the same frequencies.
// ---------------------------------------------------------------------------
struct Node {
    std::uint64_t freq;
    int symbol;  // 0..255 for leaves, -1 for internal nodes
    int order;   // creation order, used only to break ties
    Node* left = nullptr;
    Node* right = nullptr;
    bool isLeaf() const { return left == nullptr && right == nullptr; }
};

// std::priority_queue is a MAX-heap by default. We want the SMALLEST
// frequency on top, so our comparator says "a is lower priority than b
// when a has the larger frequency".
struct NodeGreater {
    bool operator()(const Node* a, const Node* b) const {
        if (a->freq != b->freq) return a->freq > b->freq;
        return a->order > b->order;
    }
};

// ---------------------------------------------------------------------------
// STEP 3: Build the tree with a min-heap, then read the codes off it.
// ---------------------------------------------------------------------------
class HuffmanTree {
public:
    explicit HuffmanTree(const FreqTable& freq) { build(freq); }
    HuffmanTree(const HuffmanTree&) = delete;  // nodes point into arena_
    HuffmanTree& operator=(const HuffmanTree&) = delete;

    const Node* root() const { return root_; }
    const std::array<std::string, 256>& codes() const { return codes_; }

private:
    // std::deque never moves existing elements when we push_back, so the
    // raw Node* pointers stay valid, and the arena frees everything for us
    // (no manual new/delete, no leaks).
    std::deque<Node> arena_;
    Node* root_ = nullptr;
    std::array<std::string, 256> codes_;

    Node* makeNode(std::uint64_t f, int sym, int order, Node* l, Node* r) {
        arena_.push_back(Node{f, sym, order, l, r});
        return &arena_.back();
    }

    void build(const FreqTable& freq) {
        std::priority_queue<Node*, std::vector<Node*>, NodeGreater> pq;
        int order = 0;

        for (int s = 0; s < 256; ++s)
            if (freq[s] > 0) pq.push(makeNode(freq[s], s, order++, nullptr, nullptr));

        if (pq.empty()) return;  // empty input -> empty tree

        if (pq.size() == 1) {
            // Only one distinct symbol: a lone leaf would get an EMPTY code
            // (0 bits). Give it a parent so its code is "0" (1 bit).
            Node* only = pq.top();
            root_ = makeNode(only->freq, -1, order++, only, nullptr);
        } else {
            while (pq.size() > 1) {  // the greedy step
                Node* a = pq.top(); pq.pop();  // least frequent
                Node* b = pq.top(); pq.pop();  // second least frequent
                pq.push(makeNode(a->freq + b->freq, -1, order++, a, b));
            }
            root_ = pq.top();
        }
        std::string path;
        assignCodes(root_, path);
    }

    // Depth-first walk: left edge = '0', right edge = '1'.
    void assignCodes(const Node* n, std::string& path) {
        if (n->isLeaf()) { codes_[n->symbol] = path; return; }
        if (n->left)  { path.push_back('0'); assignCodes(n->left, path);  path.pop_back(); }
        if (n->right) { path.push_back('1'); assignCodes(n->right, path); path.pop_back(); }
    }
};

// ---------------------------------------------------------------------------
// STEP 4: File format.
//   [4 bytes "HUF1"] [8 bytes original size] [2 bytes #symbols]
//   [#symbols x (1 byte symbol + 4 bytes frequency)]
//   [packed bits, MSB first, last byte zero-padded]
// We store the frequency table (not the tree); the decoder rebuilds the
// identical tree from it thanks to the deterministic tie-breaking above.
// ---------------------------------------------------------------------------
void putU(Bytes& out, std::uint64_t v, int nbytes) {
    for (int i = 0; i < nbytes; ++i) out.push_back(static_cast<Byte>(v >> (8 * i)));
}
std::uint64_t getU(const Bytes& in, std::size_t& pos, int nbytes) {
    if (pos > in.size() || static_cast<std::size_t>(nbytes) > in.size() - pos)
        throw std::runtime_error("truncated file");
    std::uint64_t v = 0;
    for (int i = 0; i < nbytes; ++i) v |= static_cast<std::uint64_t>(in[pos++]) << (8 * i);
    return v;
}

Bytes compress(const Bytes& data) {
    FreqTable freq = countFrequencies(data);
    HuffmanTree tree(freq);

    Bytes out = {'H', 'U', 'F', '1'};
    putU(out, data.size(), 8);

    std::uint16_t distinct = 0;
    for (auto f : freq) if (f) ++distinct;
    putU(out, distinct, 2);
    for (int s = 0; s < 256; ++s) {
        if (!freq[s]) continue;
        if (freq[s] > 0xFFFFFFFFull) throw std::runtime_error("input too large for 32-bit counts");
        out.push_back(static_cast<Byte>(s));
        putU(out, freq[s], 4);
    }

    // Bit packing: collect bits in `cur`, flush every 8.
    Byte cur = 0;
    int nbits = 0;
    for (Byte b : data) {
        for (char c : tree.codes()[b]) {
            cur = static_cast<Byte>((cur << 1) | (c == '1'));
            if (++nbits == 8) { out.push_back(cur); cur = 0; nbits = 0; }
        }
    }
    if (nbits) out.push_back(static_cast<Byte>(cur << (8 - nbits)));  // pad with zeros
    return out;
}

Bytes decompress(const Bytes& in) {
    if (in.size() < 14 || in[0] != 'H' || in[1] != 'U' || in[2] != 'F' || in[3] != '1')
        throw std::runtime_error("not a HUF1 file");
    std::size_t pos = 4;
    std::uint64_t originalSize = getU(in, pos, 8);
    std::uint64_t distinct = getU(in, pos, 2);
    if (distinct > 256)
        throw std::runtime_error("corrupt header (invalid symbol count)");

    FreqTable freq{};
    std::array<bool, 256> seen{};
    std::uint64_t totalFreq = 0;
    for (std::uint64_t i = 0; i < distinct; ++i) {
        Byte s = static_cast<Byte>(getU(in, pos, 1));
        if (seen[s]) throw std::runtime_error("corrupt header (duplicate symbol)");
        seen[s] = true;
        std::uint64_t f = getU(in, pos, 4);
        if (f == 0) throw std::runtime_error("corrupt header (zero frequency)");
        freq[s] = f;
        totalFreq += f;
    }
    if (totalFreq != originalSize)
        throw std::runtime_error("corrupt header (size mismatch)");

    Bytes out;
    if (originalSize == 0) return out;

    // Every encoded symbol needs at least 1 bit, so payload needs >= ceil(originalSize / 8) bytes.
    std::uint64_t minPayloadBytes = (originalSize / 8) + (originalSize % 8 != 0 ? 1 : 0);
    if (static_cast<std::uint64_t>(in.size() - pos) < minPayloadBytes)
        throw std::runtime_error("corrupt data (too short)");
    if (originalSize > out.max_size())
        throw std::runtime_error("output size exceeds memory limit");

    HuffmanTree tree(freq);
    const Node* node = tree.root();
    if (!node) throw std::runtime_error("corrupt header (empty tree)");

    out.reserve(static_cast<std::size_t>(originalSize));

    // Decoding: follow bits down the tree; at a leaf emit the symbol and restart.
    for (; pos < in.size() && out.size() < originalSize; ++pos) {
        for (int bit = 7; bit >= 0 && out.size() < originalSize; --bit) {
            node = ((in[pos] >> bit) & 1) ? node->right : node->left;
            if (!node) throw std::runtime_error("corrupt data");
            if (node->isLeaf()) {
                out.push_back(static_cast<Byte>(node->symbol));
                node = tree.root();
            }
        }
    }
    if (out.size() != originalSize) throw std::runtime_error("corrupt data (too short)");
    return out;
}

// ---------------------------------------------------------------------------
// STEP 5: Measure efficiency.
// Shannon entropy H = -sum p*log2(p) is the theoretical minimum average
// bits/symbol for coding each byte independently. Huffman guarantees
//        H  <=  average code length  <  H + 1.
// ---------------------------------------------------------------------------
std::string printable(int s) {
    if (s == ' ') return "' '";
    if (s == '\n') return "\\n";
    if (s == '\r') return "\\r";
    if (s == '\t') return "\\t";
    if (s < 32 || s > 126) {
        constexpr char hex[] = "0123456789abcdef";
        return std::string("0x") + hex[(s >> 4) & 0xF] + hex[s & 0xF];
    }
    return std::string("'") + static_cast<char>(s) + "'";
}

void report(const Bytes& data) {
    FreqTable freq = countFrequencies(data);
    HuffmanTree tree(freq);
    const double n = static_cast<double>(data.size());

    std::vector<int> syms;
    for (int s = 0; s < 256; ++s) if (freq[s]) syms.push_back(s);
    std::stable_sort(syms.begin(), syms.end(), [&](int a, int b) { return freq[a] > freq[b]; });

    std::cout << "\nSymbol   Freq   Code\n---------------------\n";
    double entropy = 0.0;
    std::uint64_t totalBits = 0;
    for (int s : syms) {
        std::cout << std::left << std::setw(8) << printable(s) << std::setw(7) << freq[s]
                  << tree.codes()[s] << '\n';
        double p = static_cast<double>(freq[s]) / n;
        entropy -= p * std::log2(p);
        totalBits += freq[s] * static_cast<std::uint64_t>(tree.codes()[s].size());
    }
    // A single-symbol input still costs 1 bit per symbol (see build()).
    double avg = n ? static_cast<double>(totalBits) / n : 0.0;
    std::uint64_t payloadBytes = (totalBits + 7) / 8;
    Bytes packed = compress(data);

    std::cout << std::fixed << std::setprecision(3);
    std::cout << "\nOriginal size        : " << data.size() << " bytes (" << data.size() * 8 << " bits)\n"
              << "Payload (bits only)  : " << totalBits << " bits = " << payloadBytes << " bytes\n"
              << "Header               : " << 14 + 5 * syms.size() << " bytes\n"
              << "Total compressed     : " << packed.size() << " bytes\n"
              << "Entropy H            : " << entropy << " bits/symbol\n"
              << "Avg Huffman length   : " << avg << " bits/symbol\n"
              << "Payload ratio        : " << (n ? static_cast<double>(totalBits) / (n * 8.0) * 100.0 : 0.0) << " % of original\n"
              << "Total ratio          : " << (n ? static_cast<double>(packed.size()) / n * 100.0 : 0.0) << " % of original\n";

    std::cout << "Round-trip check     : " << (decompress(packed) == data ? "OK" : "FAILED") << '\n';
}

// ---------------------------------------------------------------------------
// STEP 6: Efficiency and Complexity Analysis (Part 6 — Gude Birhanu).
// Computes Compression Ratio (CR) and Space Saving Percentage (SS) for both
// payload-only and full HUF1 output, alongside time/space complexity bounds.
// ---------------------------------------------------------------------------
struct EfficiencyMetrics {
    std::size_t n = 0;                 // total input characters/bytes
    std::size_t k = 0;                 // distinct characters/symbols
    std::uint64_t originalBits = 0;
    std::uint64_t encodedBits = 0;     // L: encoded payload bit length
    std::size_t headerBytes = 0;
    std::size_t totalBytes = 0;
    double payloadCR = 0.0;            // Compressed bits / Original bits
    double payloadSS = 0.0;            // (Original - Compressed) / Original * 100
    double totalCR = 0.0;              // Total compressed bytes / Original bytes
    double totalSS = 0.0;              // (Original - Total compressed) / Original * 100
};

EfficiencyMetrics computeEfficiencyMetrics(const Bytes& data) {
    EfficiencyMetrics m;
    m.n = data.size();
    m.originalBits = static_cast<std::uint64_t>(m.n) * 8;

    FreqTable freq = countFrequencies(data);
    HuffmanTree tree(freq);
    for (int s = 0; s < 256; ++s) {
        if (freq[s] > 0) {
            ++m.k;
            m.encodedBits += freq[s] * static_cast<std::uint64_t>(tree.codes()[s].size());
        }
    }

    Bytes packed = compress(data);
    m.headerBytes = 14 + 5 * m.k;
    m.totalBytes = packed.size();

    if (m.originalBits > 0) {
        m.payloadCR = static_cast<double>(m.encodedBits) / static_cast<double>(m.originalBits);
        m.payloadSS = (1.0 - m.payloadCR) * 100.0;
        m.totalCR = static_cast<double>(m.totalBytes) / static_cast<double>(m.n);
        m.totalSS = (1.0 - m.totalCR) * 100.0;
    }
    return m;
}

void analyzeEfficiency(const Bytes& data) {
    EfficiencyMetrics m = computeEfficiencyMetrics(data);

    std::cout << "\n=== Efficiency and Complexity Analysis ===\n"
              << "Input size (n)       : " << m.n << " characters (" << m.originalBits << " bits)\n"
              << "Distinct symbols (k) : " << m.k << '\n'
              << "Encoded length (L)   : " << m.encodedBits << " bits\n\n"
              << "Time Complexity:\n"
              << "  Read & count frequencies : O(n)\n"
              << "  Create leaf nodes        : O(k)\n"
              << "  Insert leaves into heap  : O(k log k)\n"
              << "  Construct Huffman Tree   : O(k log k)\n"
              << "  Generate Huffman Codes   : O(k)\n"
              << "  Encode / Decode text     : O(n + L) / O(L)\n"
              << "  Overall Time Complexity  : O(n + k log k)\n\n"
              << "Space Complexity:\n"
              << "  Auxiliary Space          : O(k) (frequencies, tree nodes, codes)\n"
              << "  Encoded Output           : proportional to L\n\n"
              << std::fixed << std::setprecision(6)
              << "Compression Efficiency (Payload-Only):\n"
              << "  Compression Ratio (CR)   : " << m.payloadCR << '\n'
              << std::setprecision(2)
              << "  Space Saving (SS)        : " << m.payloadSS << "%\n\n"
              << std::setprecision(6)
              << "Compression Efficiency (With HUF1 Header = " << m.headerBytes << " bytes):\n"
              << "  Total Compressed Size    : " << m.totalBytes << " bytes\n"
              << "  Compression Ratio (CR)   : " << m.totalCR << '\n'
              << std::setprecision(2)
              << "  Space Saving (SS)        : " << m.totalSS << "%\n";

    if (m.totalBytes >= m.n && m.n > 0) {
        std::cout << "  Note: For small inputs, header metadata overhead (" << m.headerBytes
                  << " bytes) exceeds payload savings.\n";
    }
}

// ---------------------------------------------------------------------------
Bytes readFile(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    Bytes data;
    std::array<char, 65536> buf{};
    while (f) {
        f.read(buf.data(), static_cast<std::streamsize>(buf.size()));
        std::streamsize got = f.gcount();
        if (got > 0) {
            data.insert(data.end(),
                        reinterpret_cast<const Byte*>(buf.data()),
                        reinterpret_cast<const Byte*>(buf.data()) + got);
        }
    }
    if (f.bad() || (f.fail() && !f.eof())) throw std::runtime_error("error reading " + path);
    return data;
}
void writeFile(const std::string& path, const Bytes& d) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot write " + path);
    if (!d.empty()) {
        f.write(reinterpret_cast<const char*>(d.data()), static_cast<std::streamsize>(d.size()));
    }
    f.flush();
    if (!f) throw std::runtime_error("error writing " + path);
}

int main(int argc, char** argv) {
    try {
        std::string mode = argc > 1 ? argv[1] : "demo";
        if (mode == "demo") {
            std::string text = argc > 2 ? argv[2] : "this is an example of a huffman tree";
            report(Bytes(text.begin(), text.end()));
        } else if (mode == "analyze") {
            std::string text = argc > 2 ? argv[2] : "AAAAABBC";
            analyzeEfficiency(Bytes(text.begin(), text.end()));
        } else if (mode == "compress" && argc == 4) {
            Bytes in = readFile(argv[2]), out = compress(in);
            writeFile(argv[3], out);
            std::cout << in.size() << " -> " << out.size() << " bytes\n";
        } else if (mode == "decompress" && argc == 4) {
            writeFile(argv[3], decompress(readFile(argv[2])));
            std::cout << "done\n";
        } else {
            std::cerr << "usage: huffman [demo [text] | analyze [text] | compress in out | decompress in out]\n";
            return 1;
        }
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
        return 1;
    }
}