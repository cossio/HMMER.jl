# Score matrices, and the models of single sequences that are made from them.

# Scores of the canonical residues, in the order of the alphabets: ACDEFGHIKLMNPQRSTVWY and ACGT
const SCORE_MATRICES = Dict(
    "PAM30" => [
        6  -6  -3  -2  -8  -2  -7  -5  -7  -6  -5  -4  -2  -4  -7   0  -1  -2 -13  -8
        -6  10 -14 -14 -13  -9  -7  -6 -14 -15 -13 -11  -8 -14  -8  -3  -8  -6 -15  -4
        -3 -14   8   2 -15  -3  -4  -7  -4 -12 -11   2  -8  -2 -10  -4  -5  -8 -15 -11
        -2 -14   2   8 -14  -4  -5  -5  -4  -9  -7  -2  -5   1  -9  -4  -6  -6 -17  -8
        -8 -13 -15 -14   9  -9  -6  -2 -14  -3  -4  -9 -10 -13  -9  -6  -9  -8  -4   2
        -2  -9  -3  -4  -9   6  -9 -11  -7 -10  -8  -3  -6  -7  -9  -2  -6  -5 -15 -14
        -7  -7  -4  -5  -6  -9   9  -9  -6  -6 -10   0  -4   1  -2  -6  -7  -6  -7  -3
        -5  -6  -7  -5  -2 -11  -9   8  -6  -1  -1  -5  -8  -8  -5  -7  -2   2 -14  -6
        -7 -14  -4  -4 -14  -7  -6  -6   7  -8  -2  -1  -6  -3   0  -4  -3  -9 -12  -9
        -6 -15 -12  -9  -3 -10  -6  -1  -8   7   1  -7  -7  -5  -8  -8  -7  -2  -6  -7
        -5 -13 -11  -7  -4  -8 -10  -1  -2   1  11  -9  -8  -4  -4  -5  -4  -1 -13 -11
        -4 -11   2  -2  -9  -3   0  -5  -1  -7  -9   8  -6  -3  -6   0  -2  -8  -8  -4
        -2  -8  -8  -5 -10  -6  -4  -8  -6  -7  -8  -6   8  -3  -4  -2  -4  -6 -14 -13
        -4 -14  -2   1 -13  -7   1  -8  -3  -5  -4  -3  -3   8  -2  -5  -5  -7 -13 -12
        -7  -8 -10  -9  -9  -9  -2  -5   0  -8  -4  -6  -4  -2   8  -3  -6  -8  -2 -10
        0  -3  -4  -4  -6  -2  -6  -7  -4  -8  -5   0  -2  -5  -3   6   0  -6  -5  -7
        -1  -8  -5  -6  -9  -6  -7  -2  -3  -7  -4  -2  -4  -5  -6   0   7  -3 -13  -6
        -2  -6  -8  -6  -8  -5  -6   2  -9  -2  -1  -8  -6  -7  -8  -6  -3   7 -15  -7
        -13 -15 -15 -17  -4 -15  -7 -14 -12  -6 -13  -8 -14 -13  -2  -5 -13 -15  13  -5
        -8  -4 -11  -8   2 -14  -3  -6  -9  -7 -11  -4 -13 -12 -10  -7  -6  -7  -5  10
    ],
    "PAM70" => [
        5  -4  -1  -1  -6   0  -4  -2  -4  -4  -3  -2   0  -2  -4   1   1  -1  -9  -5
        -4   9  -9  -9  -8  -6  -5  -4  -9 -10  -9  -7  -5  -9  -5  -1  -5  -4 -11  -2
        -1  -9   6   3 -10  -1  -1  -5  -2  -8  -7   3  -4   0  -6  -1  -2  -5 -10  -7
        -1  -9   3   6  -9  -2  -2  -4  -2  -6  -4   0  -3   2  -5  -2  -3  -4 -11  -6
        -6  -8 -10  -9   8  -7  -4   0  -9  -1  -2  -6  -7  -9  -7  -4  -6  -5  -2   4
        0  -6  -1  -2  -7   6  -6  -6  -5  -7  -6  -1  -3  -4  -6   0  -3  -3 -10  -9
        -4  -5  -1  -2  -4  -6   8  -6  -3  -4  -6   1  -2   2   0  -3  -4  -4  -5  -1
        -2  -4  -5  -4   0  -6  -6   7  -4   1   1  -3  -5  -5  -3  -4  -1   3  -9  -4
        -4  -9  -2  -2  -9  -5  -3  -4   6  -5   0   0  -4  -1   2  -2  -1  -6  -7  -7
        -4 -10  -8  -6  -1  -7  -4   1  -5   6   2  -5  -5  -3  -6  -6  -4   0  -4  -4
        -3  -9  -7  -4  -2  -6  -6   1   0   2  10  -5  -5  -2  -2  -3  -2   0  -8  -7
        -2  -7   3   0  -6  -1   1  -3   0  -5  -5   6  -3  -1  -3   1   0  -5  -6  -3
        0  -5  -4  -3  -7  -3  -2  -5  -4  -5  -5  -3   7  -1  -2   0  -2  -3  -9  -9
        -2  -9   0   2  -9  -4   2  -5  -1  -3  -2  -1  -1   7   0  -3  -3  -4  -8  -8
        -4  -5  -6  -5  -7  -6   0  -3   2  -6  -2  -3  -2   0   8  -1  -4  -5   0  -7
        1  -1  -1  -2  -4   0  -3  -4  -2  -6  -3   1   0  -3  -1   5   2  -3  -3  -5
        1  -5  -2  -3  -6  -3  -4  -1  -1  -4  -2   0  -2  -3  -4   2   6  -1  -8  -4
        -1  -4  -5  -4  -5  -3  -4   3  -6   0   0  -5  -3  -4  -5  -3  -1   6 -10  -5
        -9 -11 -10 -11  -2 -10  -5  -9  -7  -4  -8  -6  -9  -8   0  -3  -8 -10  13  -3
        -5  -2  -7  -6   4  -9  -1  -4  -7  -4  -7  -3  -9  -8  -7  -5  -4  -5  -3   9
    ],
    "PAM120" => [
        3  -3   0   0  -4   1  -3  -1  -2  -3  -2  -1   1  -1  -3   1   1   0  -7  -4
        -3   9  -7  -7  -6  -4  -4  -3  -7  -7  -6  -5  -4  -7  -4   0  -3  -3  -8  -1
        0  -7   5   3  -7   0   0  -3  -1  -5  -4   2  -3   1  -3   0  -1  -3  -8  -5
        0  -7   3   5  -7  -1  -1  -3  -1  -4  -3   1  -2   2  -3  -1  -2  -3  -8  -5
        -4  -6  -7  -7   8  -5  -3   0  -7   0  -1  -4  -5  -6  -5  -3  -4  -3  -1   4
        1  -4   0  -1  -5   5  -4  -4  -3  -5  -4   0  -2  -3  -4   1  -1  -2  -8  -6
        -3  -4   0  -1  -3  -4   7  -4  -2  -3  -4   2  -1   3   1  -2  -3  -3  -3  -1
        -1  -3  -3  -3   0  -4  -4   6  -3   1   1  -2  -3  -3  -2  -2   0   3  -6  -2
        -2  -7  -1  -1  -7  -3  -2  -3   5  -4   0   1  -2   0   2  -1  -1  -4  -5  -5
        -3  -7  -5  -4   0  -5  -3   1  -4   5   3  -4  -3  -2  -4  -4  -3   1  -3  -2
        -2  -6  -4  -3  -1  -4  -4   1   0   3   8  -3  -3  -1  -1  -2  -1   1  -6  -4
        -1  -5   2   1  -4   0   2  -2   1  -4  -3   4  -2   0  -1   1   0  -3  -4  -2
        1  -4  -3  -2  -5  -2  -1  -3  -2  -3  -3  -2   6   0  -1   1  -1  -2  -7  -6
        -1  -7   1   2  -6  -3   3  -3   0  -2  -1   0   0   6   1  -2  -2  -3  -6  -5
        -3  -4  -3  -3  -5  -4   1  -2   2  -4  -1  -1  -1   1   6  -1  -2  -3   1  -5
        1   0   0  -1  -3   1  -2  -2  -1  -4  -2   1   1  -2  -1   3   2  -2  -2  -3
        1  -3  -1  -2  -4  -1  -3   0  -1  -3  -1   0  -1  -2  -2   2   4   0  -6  -3
        0  -3  -3  -3  -3  -2  -3   3  -4   1   1  -3  -2  -3  -3  -2   0   5  -8  -3
        -7  -8  -8  -8  -1  -8  -3  -6  -5  -3  -6  -4  -7  -6   1  -2  -6  -8  12  -2
        -4  -1  -5  -5   4  -6  -1  -2  -5  -2  -4  -2  -6  -5  -5  -3  -3  -3  -2   8
    ],
    "PAM240" => [
        2  -2   0   0  -4   1  -1  -1  -1  -2  -1   0   1   0  -2   1   1   0  -6  -4
        -2  12  -5  -6  -5  -4  -4  -2  -6  -6  -5  -4  -3  -6  -4   0  -2  -2  -8   0
        0  -5   4   4  -6   1   1  -2   0  -4  -3   2  -1   2  -1   0   0  -2  -7  -4
        0  -6   4   4  -6   0   1  -2   0  -3  -2   1  -1   3  -1   0   0  -2  -7  -4
        -4  -5  -6  -6   9  -5  -2   1  -5   2   0  -4  -5  -5  -5  -3  -3  -1   0   7
        1  -4   1   0  -5   5  -2  -3  -2  -4  -3   0  -1  -1  -3   1   0  -1  -7  -5
        -1  -4   1   1  -2  -2   7  -3   0  -2  -2   2   0   3   2  -1  -1  -2  -3   0
        -1  -2  -2  -2   1  -3  -3   5  -2   2   2  -2  -2  -2  -2  -1   0   4  -5  -1
        -1  -6   0   0  -5  -2   0  -2   5  -3   0   1  -1   1   3   0   0  -3  -4  -5
        -2  -6  -4  -3   2  -4  -2   2  -3   6   4  -3  -3  -2  -3  -3  -2   2  -2  -1
        -1  -5  -3  -2   0  -3  -2   2   0   4   7  -2  -2  -1   0  -2  -1   2  -4  -3
        0  -4   2   1  -4   0   2  -2   1  -3  -2   2  -1   1   0   1   0  -2  -4  -2
        1  -3  -1  -1  -5  -1   0  -2  -1  -3  -2  -1   6   0   0   1   0  -1  -6  -5
        0  -6   2   3  -5  -1   3  -2   1  -2  -1   1   0   4   1  -1  -1  -2  -5  -4
        -2  -4  -1  -1  -5  -3   2  -2   3  -3   0   0   0   1   6   0  -1  -3   2  -4
        1   0   0   0  -3   1  -1  -1   0  -3  -2   1   1  -1   0   2   1  -1  -3  -3
        1  -2   0   0  -3   0  -1   0   0  -2  -1   0   0  -1  -1   1   3   0  -5  -3
        0  -2  -2  -2  -1  -1  -2   4  -3   2   2  -2  -1  -2  -3  -1   0   4  -6  -3
        -6  -8  -7  -7   0  -7  -3  -5  -4  -2  -4  -4  -6  -5   2  -3  -5  -6  17   0
        -4   0  -4  -4   7  -5   0  -1  -5  -1  -3  -2  -5  -4  -4  -3  -3  -3   0  10
    ],
    "BLOSUM45" => [
        5  -1  -2  -1  -2   0  -2  -1  -1  -1  -1  -1  -1  -1  -2   1   0   0  -2  -2
        -1  12  -3  -3  -2  -3  -3  -3  -3  -2  -2  -2  -4  -3  -3  -1  -1  -1  -5  -3
        -2  -3   7   2  -4  -1   0  -4   0  -3  -3   2  -1   0  -1   0  -1  -3  -4  -2
        -1  -3   2   6  -3  -2   0  -3   1  -2  -2   0   0   2   0   0  -1  -3  -3  -2
        -2  -2  -4  -3   8  -3  -2   0  -3   1   0  -2  -3  -4  -2  -2  -1   0   1   3
        0  -3  -1  -2  -3   7  -2  -4  -2  -3  -2   0  -2  -2  -2   0  -2  -3  -2  -3
        -2  -3   0   0  -2  -2  10  -3  -1  -2   0   1  -2   1   0  -1  -2  -3  -3   2
        -1  -3  -4  -3   0  -4  -3   5  -3   2   2  -2  -2  -2  -3  -2  -1   3  -2   0
        -1  -3   0   1  -3  -2  -1  -3   5  -3  -1   0  -1   1   3  -1  -1  -2  -2  -1
        -1  -2  -3  -2   1  -3  -2   2  -3   5   2  -3  -3  -2  -2  -3  -1   1  -2   0
        -1  -2  -3  -2   0  -2   0   2  -1   2   6  -2  -2   0  -1  -2  -1   1  -2   0
        -1  -2   2   0  -2   0   1  -2   0  -3  -2   6  -2   0   0   1   0  -3  -4  -2
        -1  -4  -1   0  -3  -2  -2  -2  -1  -3  -2  -2   9  -1  -2  -1  -1  -3  -3  -3
        -1  -3   0   2  -4  -2   1  -2   1  -2   0   0  -1   6   1   0  -1  -3  -2  -1
        -2  -3  -1   0  -2  -2   0  -3   3  -2  -1   0  -2   1   7  -1  -1  -2  -2  -1
        1  -1   0   0  -2   0  -1  -2  -1  -3  -2   1  -1   0  -1   4   2  -1  -4  -2
        0  -1  -1  -1  -1  -2  -2  -1  -1  -1  -1   0  -1  -1  -1   2   5   0  -3  -1
        0  -1  -3  -3   0  -3  -3   3  -2   1   1  -3  -3  -3  -2  -1   0   5  -3  -1
        -2  -5  -4  -3   1  -2  -3  -2  -2  -2  -2  -4  -3  -2  -2  -4  -3  -3  15   3
        -2  -3  -2  -2   3  -3   2   0  -1   0   0  -2  -3  -1  -1  -2  -1  -1   3   8
    ],
    "BLOSUM50" => [
        5  -1  -2  -1  -3   0  -2  -1  -1  -2  -1  -1  -1  -1  -2   1   0   0  -3  -2
        -1  13  -4  -3  -2  -3  -3  -2  -3  -2  -2  -2  -4  -3  -4  -1  -1  -1  -5  -3
        -2  -4   8   2  -5  -1  -1  -4  -1  -4  -4   2  -1   0  -2   0  -1  -4  -5  -3
        -1  -3   2   6  -3  -3   0  -4   1  -3  -2   0  -1   2   0  -1  -1  -3  -3  -2
        -3  -2  -5  -3   8  -4  -1   0  -4   1   0  -4  -4  -4  -3  -3  -2  -1   1   4
        0  -3  -1  -3  -4   8  -2  -4  -2  -4  -3   0  -2  -2  -3   0  -2  -4  -3  -3
        -2  -3  -1   0  -1  -2  10  -4   0  -3  -1   1  -2   1   0  -1  -2  -4  -3   2
        -1  -2  -4  -4   0  -4  -4   5  -3   2   2  -3  -3  -3  -4  -3  -1   4  -3  -1
        -1  -3  -1   1  -4  -2   0  -3   6  -3  -2   0  -1   2   3   0  -1  -3  -3  -2
        -2  -2  -4  -3   1  -4  -3   2  -3   5   3  -4  -4  -2  -3  -3  -1   1  -2  -1
        -1  -2  -4  -2   0  -3  -1   2  -2   3   7  -2  -3   0  -2  -2  -1   1  -1   0
        -1  -2   2   0  -4   0   1  -3   0  -4  -2   7  -2   0  -1   1   0  -3  -4  -2
        -1  -4  -1  -1  -4  -2  -2  -3  -1  -4  -3  -2  10  -1  -3  -1  -1  -3  -4  -3
        -1  -3   0   2  -4  -2   1  -3   2  -2   0   0  -1   7   1   0  -1  -3  -1  -1
        -2  -4  -2   0  -3  -3   0  -4   3  -3  -2  -1  -3   1   7  -1  -1  -3  -3  -1
        1  -1   0  -1  -3   0  -1  -3   0  -3  -2   1  -1   0  -1   5   2  -2  -4  -2
        0  -1  -1  -1  -2  -2  -2  -1  -1  -1  -1   0  -1  -1  -1   2   5   0  -3  -2
        0  -1  -4  -3  -1  -4  -4   4  -3   1   1  -3  -3  -3  -3  -2   0   5  -3  -1
        -3  -5  -5  -3   1  -3  -3  -3  -3  -2  -1  -4  -4  -1  -3  -4  -3  -3  15   2
        -2  -3  -3  -2   4  -3   2  -1  -2  -1   0  -2  -3  -1  -1  -2  -2  -1   2   8
    ],
    "BLOSUM62" => [
        4   0  -2  -1  -2   0  -2  -1  -1  -1  -1  -2  -1  -1  -1   1   0   0  -3  -2
        0   9  -3  -4  -2  -3  -3  -1  -3  -1  -1  -3  -3  -3  -3  -1  -1  -1  -2  -2
        -2  -3   6   2  -3  -1  -1  -3  -1  -4  -3   1  -1   0  -2   0  -1  -3  -4  -3
        -1  -4   2   5  -3  -2   0  -3   1  -3  -2   0  -1   2   0   0  -1  -2  -3  -2
        -2  -2  -3  -3   6  -3  -1   0  -3   0   0  -3  -4  -3  -3  -2  -2  -1   1   3
        0  -3  -1  -2  -3   6  -2  -4  -2  -4  -3   0  -2  -2  -2   0  -2  -3  -2  -3
        -2  -3  -1   0  -1  -2   8  -3  -1  -3  -2   1  -2   0   0  -1  -2  -3  -2   2
        -1  -1  -3  -3   0  -4  -3   4  -3   2   1  -3  -3  -3  -3  -2  -1   3  -3  -1
        -1  -3  -1   1  -3  -2  -1  -3   5  -2  -1   0  -1   1   2   0  -1  -2  -3  -2
        -1  -1  -4  -3   0  -4  -3   2  -2   4   2  -3  -3  -2  -2  -2  -1   1  -2  -1
        -1  -1  -3  -2   0  -3  -2   1  -1   2   5  -2  -2   0  -1  -1  -1   1  -1  -1
        -2  -3   1   0  -3   0   1  -3   0  -3  -2   6  -2   0   0   1   0  -3  -4  -2
        -1  -3  -1  -1  -4  -2  -2  -3  -1  -3  -2  -2   7  -1  -2  -1  -1  -2  -4  -3
        -1  -3   0   2  -3  -2   0  -3   1  -2   0   0  -1   5   1   0  -1  -2  -2  -1
        -1  -3  -2   0  -3  -2   0  -3   2  -2  -1   0  -2   1   5  -1  -1  -3  -3  -2
        1  -1   0   0  -2   0  -1  -2   0  -2  -1   1  -1   0  -1   4   1  -2  -3  -2
        0  -1  -1  -1  -2  -2  -2  -1  -1  -1  -1   0  -1  -1  -1   1   5   0  -2  -2
        0  -1  -3  -2  -1  -3  -3   3  -2   1   1  -3  -2  -2  -3  -2   0   4  -3  -1
        -3  -2  -4  -3   1  -2  -2  -3  -3  -2  -1  -4  -4  -2  -3  -3  -2  -3  11   2
        -2  -2  -3  -2   3  -3   2  -1  -2  -1  -1  -2  -3  -1  -2  -2  -2  -1   2   7
    ],
    "BLOSUM80" => [
        7  -1  -3  -2  -4   0  -3  -3  -1  -3  -2  -3  -1  -2  -3   2   0  -1  -5  -4
        -1  13  -7  -7  -4  -6  -7  -2  -6  -3  -3  -5  -6  -5  -6  -2  -2  -2  -5  -5
        -3  -7  10   2  -6  -3  -2  -7  -2  -7  -6   2  -3  -1  -3  -1  -2  -6  -8  -6
        -2  -7   2   8  -6  -4   0  -6   1  -6  -4  -1  -2   3  -1  -1  -2  -4  -6  -5
        -4  -4  -6  -6  10  -6  -2  -1  -5   0   0  -6  -6  -5  -5  -4  -4  -2   0   4
        0  -6  -3  -4  -6   9  -4  -7  -3  -7  -5  -1  -5  -4  -4  -1  -3  -6  -6  -6
        -3  -7  -2   0  -2  -4  12  -6  -1  -5  -4   1  -4   1   0  -2  -3  -5  -4   3
        -3  -2  -7  -6  -1  -7  -6   7  -5   2   2  -6  -5  -5  -5  -4  -2   4  -5  -3
        -1  -6  -2   1  -5  -3  -1  -5   8  -4  -3   0  -2   2   3  -1  -1  -4  -6  -4
        -3  -3  -7  -6   0  -7  -5   2  -4   6   3  -6  -5  -4  -4  -4  -3   1  -4  -2
        -2  -3  -6  -4   0  -5  -4   2  -3   3   9  -4  -4  -1  -3  -3  -1   1  -3  -3
        -3  -5   2  -1  -6  -1   1  -6   0  -6  -4   9  -4   0  -1   1   0  -5  -7  -4
        -1  -6  -3  -2  -6  -5  -4  -5  -2  -5  -4  -4  12  -3  -3  -2  -3  -4  -7  -6
        -2  -5  -1   3  -5  -4   1  -5   2  -4  -1   0  -3   9   1  -1  -1  -4  -4  -3
        -3  -6  -3  -1  -5  -4   0  -5   3  -4  -3  -1  -3   1   9  -2  -2  -4  -5  -4
        2  -2  -1  -1  -4  -1  -2  -4  -1  -4  -3   1  -2  -1  -2   7   2  -3  -6  -3
        0  -2  -2  -2  -4  -3  -3  -2  -1  -3  -1   0  -3  -1  -2   2   8   0  -5  -3
        -1  -2  -6  -4  -2  -6  -5   4  -4   1   1  -5  -4  -4  -4  -3   0   7  -5  -3
        -5  -5  -8  -6   0  -6  -4  -5  -6  -4  -3  -7  -7  -4  -5  -6  -5  -5  16   3
        -4  -5  -6  -5   4  -6   3  -3  -4  -2  -3  -4  -6  -3  -4  -3  -3  -3   3  11
    ],
    "BLOSUM90" => [
        5  -1  -3  -1  -3   0  -2  -2  -1  -2  -2  -2  -1  -1  -2   1   0  -1  -4  -3
        -1   9  -5  -6  -3  -4  -5  -2  -4  -2  -2  -4  -4  -4  -5  -2  -2  -2  -4  -4
        -3  -5   7   1  -5  -2  -2  -5  -1  -5  -4   1  -3  -1  -3  -1  -2  -5  -6  -4
        -1  -6   1   6  -5  -3  -1  -4   0  -4  -3  -1  -2   2  -1  -1  -1  -3  -5  -4
        -3  -3  -5  -5   7  -5  -2  -1  -4   0  -1  -4  -4  -4  -4  -3  -3  -2   0   3
        0  -4  -2  -3  -5   6  -3  -5  -2  -5  -4  -1  -3  -3  -3  -1  -3  -5  -4  -5
        -2  -5  -2  -1  -2  -3   8  -4  -1  -4  -3   0  -3   1   0  -2  -2  -4  -3   1
        -2  -2  -5  -4  -1  -5  -4   5  -4   1   1  -4  -4  -4  -4  -3  -1   3  -4  -2
        -1  -4  -1   0  -4  -2  -1  -4   6  -3  -2   0  -2   1   2  -1  -1  -3  -5  -3
        -2  -2  -5  -4   0  -5  -4   1  -3   5   2  -4  -4  -3  -3  -3  -2   0  -3  -2
        -2  -2  -4  -3  -1  -4  -3   1  -2   2   7  -3  -3   0  -2  -2  -1   0  -2  -2
        -2  -4   1  -1  -4  -1   0  -4   0  -4  -3   7  -3   0  -1   0   0  -4  -5  -3
        -1  -4  -3  -2  -4  -3  -3  -4  -2  -4  -3  -3   8  -2  -3  -2  -2  -3  -5  -4
        -1  -4  -1   2  -4  -3   1  -4   1  -3   0   0  -2   7   1  -1  -1  -3  -3  -3
        -2  -5  -3  -1  -4  -3   0  -4   2  -3  -2  -1  -3   1   6  -1  -2  -3  -4  -3
        1  -2  -1  -1  -3  -1  -2  -3  -1  -3  -2   0  -2  -1  -1   5   1  -2  -4  -3
        0  -2  -2  -1  -3  -3  -2  -1  -1  -2  -1   0  -2  -1  -2   1   6  -1  -4  -2
        -1  -2  -5  -3  -2  -5  -4   3  -3   0   0  -4  -3  -3  -3  -2  -1   5  -3  -3
        -4  -4  -6  -5   0  -4  -3  -4  -5  -3  -2  -5  -5  -3  -4  -4  -4  -3  11   2
        -3  -4  -4  -4   3  -5   1  -2  -3  -2  -2  -3  -4  -3  -3  -3  -2  -3   2   8
    ],
    "DNA1" => [
        41 -32 -26 -26
        -32  39 -38 -17
        -26 -38  46 -31
        -26 -17 -31  39
    ],
)

"""
How to make a model from one sequence. `conditional[b + 1, a + 1]` is the probability of the
canonical residue `b` at a position where the sequence has residue `a`, which can be degenerate.
`popen` and `pextend` are the probabilities of opening and of extending a gap.
"""
struct ScoreSystem
    abc::Alphabet
    conditional::Matrix{Float64}
    popen::Float64
    pextend::Float64
end

"""
    ScoreSystem(abc; popen=0.02, pextend=0.4, mx=nothing, mxfile=nothing)

Use the score matrix `mx`, which is the name of a built-in one or a matrix, or the one in `mxfile`. The
default is BLOSUM62 or, for nucleic acids, DNA1.
"""
function ScoreSystem(abc::Alphabet; popen::Real = 0.02, pextend::Real = 0.4, mx = nothing, mxfile = nothing)
    check_gap_probabilities(popen, pextend)
    exclusive(; mx, mxfile)
    scores = if mx isa AbstractMatrix
        size(mx) == (abc.K, abc.K) || throw(ArgumentError("`mx` must have a row and a column for each of the $(abc.K) residues"))
        Matrix{Int}(mx)
    elseif isnothing(mxfile)
        name = something(mx, isnucleic(abc) ? "DNA1" : "BLOSUM62")
        matrix = get(SCORE_MATRICES, name, nothing)
        (isnothing(matrix) || size(matrix, 1) != abc.K) && fail("no matrix named ", name, " is available as a built-in")
        matrix
    else
        read_score_matrix(mxfile, abc)
    end
    return ScoreSystem(abc, conditional_probabilities(scores, abc), popen, pextend)
end

# Default gap probabilities of the models of single nucleic sequences
const DNA_GAP_OPEN = 0.03125
const DNA_GAP_EXTEND = 0.75

"""
    read_score_matrix(path, abc) -> Matrix{Int}

Read a score matrix from a file in the format of NCBI BLAST, to use as the option `mx` of
[`build`](@ref) and the searches with sequences. It has the scores of the canonical residues, in the
order of the alphabet `abc`: `AMINO`, `DNA` or `RNA`.
"""
function read_score_matrix(path, abc::Alphabet)
    isfile(path) || fail("Failed to find or open matrix file ", path)
    invalid(msg...) = fail("Failed to read matrix from ", path, ": ", msg...)
    rows = filter!(!isempty, [split(first(eachsplit(line, '#'))) for line in eachline(path)])
    isempty(rows) && invalid("file appears to be empty")
    labels = popfirst!(rows)
    length(labels) <= abc.Kp || invalid("Header contains more residues than expected for alphabet")
    codes = map(labels) do label
        ncodeunits(label) == 1 || invalid("Header can only contain single-char labels; ", label, " is invalid")
        x = abc.inmap[codeunit(label, 1) + 1]
        x < abc.Kp || invalid("Don't know how to deal with residue ", label, " in matrix file")
        x + 1
    end
    for x in 1:(abc.K)
        x in codes || invalid("Expected to see a column for residue ", Char(abc.sym[x]))
    end
    length(rows) == length(codes) || invalid("expected ", length(codes), " rows of scores, not ", length(rows))
    scores = zeros(Int, abc.Kp, abc.Kp)
    for (row, x, label) in zip(rows, codes, labels)
        first(row) == label && popfirst!(row)
        length(row) == length(codes) || invalid("expected ", length(codes), " scores for ", label, ", not ", length(row))
        for (field, y) in zip(row, codes)
            score = tryparse(Int, field)
            isnothing(score) && invalid("invalid score ", field)
            scores[x, y] = score
        end
    end
    return scores[1:(abc.K), 1:(abc.K)]
end

"""
Scores are log odds ratios, in units of `lambda`. Find the `lambda` that makes the implied joint
probabilities of aligned residues add up to one, and get the conditional ones from these.
"""
function conditional_probabilities(scores::Matrix{Int}, abc::Alphabet)
    K = abc.K
    f = Float64.(Background(abc).f)
    function excess(lambda) # and its derivative
        fx = dfx = 0.0
        for i in 1:K, j in 1:K
            p = f[i] * f[j] * exp(lambda * scores[i, j])
            fx += p
            dfx += p * scores[i, j]
        end
        return fx - 1.0, dfx
    end
    # start above the root, because 0 is a root too
    best = maximum(scores)
    lambda = best > 0 ? 1.0 / best : Inf
    while lambda < 50 && first(excess(lambda)) <= 0
        lambda *= 2
    end
    lambda < 50 || fail("score matrix has no valid solution for lambda")
    fx, dfx = excess(lambda)
    converged = false
    for _ in 1:100
        previous = lambda
        lambda -= fx / dfx
        fx, dfx = excess(lambda)
        converged = fx == 0 || abs(lambda - previous) < 1.0e-15 + 1.0e-15 * lambda
        converged && break
    end
    converged || fail("failed to solve score matrix for lambda")

    conditional = zeros(K, abc.Kp) # stays 0 for gaps, nonresidues and missing data
    for a in 1:K, b in 1:K
        conditional[b, a] = f[a] * f[b] * exp(lambda * scores[a, b])
    end
    for a in (K + 2):(abc.Kp - 2), b in 1:K
        conditional[b, a] = foldl((s, i) -> abc.degen[i, a] ? s + conditional[b, i] : s, 1:K; init = 0.0)
    end
    for a in 1:(abc.Kp - 2)
        total = foldl(+, view(conditional, :, a); init = 0.0)
        total == 0 || (conditional[:, a] ./= total)
    end
    return conditional
end

"The model of a sequence, without its E-value parameters."
function sequence_model(sq::Sequence, system::ScoreSystem)
    abc = system.abc
    dsq = digitized(sq, abc).residues
    M = length(dsq)
    M > 0 || fail("sequence ", sq.name, " is empty")
    hmm = ProfileHMM(M, abc; name = sq.name)
    bg = Background(abc)
    popen, pextend = system.popen, system.pextend
    for k in 1:M
        hmm.match[:, k + 1] .= view(system.conditional, :, dsq[k] + 1)
    end
    hmm.match[1, 1] = 1
    hmm.insert .= bg.f
    hmm.transitions .= (1.0 - 2 * popen, popen, popen, 1.0 - pextend, pextend, 1.0 - pextend, pextend)
    hmm.transitions[[MM, MD, DM, DD], M + 1] .= (1.0 - popen, 0.0, 1.0, 0.0)
    hmm.nseq = 1
    hmm.comlog = "[HMM created from a query sequence]"
    hmm.date = c_time()
    set_composition!(hmm)
    # The consensus is the sequence, in upper case where the model is confident about it. For
    # degenerate residues C reads the probability past the end of the array of node k, that is,
    # in node k + 1. This only matters for the case of the letter.
    threshold = abc.type === :amino ? 0.5f0 : 0.9f0
    hmm.consensus = map(1:M) do k
        i = LinearIndices(hmm.match)[1, k + 1] + dsq[k]
        c = symbol(abc, dsq[k])
        get(hmm.match, i, 0.0f0) >= threshold ? upperbyte(c) : lowerbyte(c)
    end
    return hmm
end

"""
    build(sequence; popen=0.02, pextend=0.4, mx="BLOSUM62", mxfile=nothing, abc=AMINO, calibration...)

Build a profile HMM from a single [`Sequence`](@ref), as `phmmer` does with its queries.

The probabilities of residues come from a score matrix: `mx` is the name of a built-in one
(PAM30, PAM70, PAM120, PAM240, BLOSUM45, BLOSUM50, BLOSUM62, BLOSUM80, BLOSUM90 or, for nucleic
acids, DNA1), or a matrix of integers with the residues in alphabetical order, and `mxfile` is the path
of a file with another, as for [`read_score_matrix`](@ref). `popen` and `pextend` are the
probabilities of opening and of extending a gap. `abc` is the alphabet of `sequence`, if it is
text. `seed`, `EmL`, `EmN`, `EvL`, `EvN`, `EfL`, `EfN` and `Eft` control the calibration of
E-values, as when building from an alignment.
"""
function build(sq::Sequence; abc::Alphabet = something(sq.abc, AMINO), popen = 0.02, pextend = 0.4, mx = nothing, mxfile = nothing, calibration...)
    return build(sq, ScoreSystem(abc; popen, pextend, mx, mxfile); calibration...)
end
function build(sq::Sequence, system::ScoreSystem; calibration...)
    options = BuildOptions(; calibration...).calibration
    hmm = sequence_model(sq, system)
    calibrate!(hmm, Background(hmm.abc); options...)
    isnucleic(hmm.abc) && (hmm.max_length = maximum_length(hmm))
    return hmm
end
