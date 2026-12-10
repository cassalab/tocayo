"""Amino-acid tables: 1- and 3-letter codes and Grantham (1974) distances."""

ONE2THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly",
             "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser",
             "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Ter", "U": "Sec"}
THREE2ONE = {v: k for k, v in ONE2THREE.items() if k not in ("X",)}

_G = """
Ser Arg 110 Ser Leu 145 Ser Pro 74 Ser Thr 58 Ser Ala 99 Ser Val 124 Ser Gly 56 Ser Ile 142 Ser Phe 155 Ser Tyr 144
Ser Cys 112 Ser His 89 Ser Gln 68 Ser Asn 46 Ser Lys 121 Ser Asp 65 Ser Glu 80 Ser Met 135 Ser Trp 177
Arg Leu 102 Arg Pro 103 Arg Thr 71 Arg Ala 112 Arg Val 96 Arg Gly 125 Arg Ile 97 Arg Phe 97 Arg Tyr 77 Arg Cys 180
Arg His 29 Arg Gln 43 Arg Asn 86 Arg Lys 26 Arg Asp 96 Arg Glu 54 Arg Met 91 Arg Trp 101
Leu Pro 98 Leu Thr 92 Leu Ala 96 Leu Val 32 Leu Gly 138 Leu Ile 5 Leu Phe 22 Leu Tyr 36 Leu Cys 198 Leu His 99
Leu Gln 113 Leu Asn 153 Leu Lys 107 Leu Asp 172 Leu Glu 138 Leu Met 15 Leu Trp 61
Pro Thr 38 Pro Ala 27 Pro Val 68 Pro Gly 42 Pro Ile 95 Pro Phe 114 Pro Tyr 110 Pro Cys 169 Pro His 77 Pro Gln 76
Pro Asn 91 Pro Lys 103 Pro Asp 108 Pro Glu 93 Pro Met 87 Pro Trp 147
Thr Ala 58 Thr Val 69 Thr Gly 59 Thr Ile 89 Thr Phe 103 Thr Tyr 92 Thr Cys 149 Thr His 47 Thr Gln 42 Thr Asn 65
Thr Lys 78 Thr Asp 85 Thr Glu 65 Thr Met 81 Thr Trp 128
Ala Val 64 Ala Gly 60 Ala Ile 94 Ala Phe 113 Ala Tyr 112 Ala Cys 195 Ala His 86 Ala Gln 91 Ala Asn 111 Ala Lys 106
Ala Asp 126 Ala Glu 107 Ala Met 84 Ala Trp 148
Val Gly 109 Val Ile 29 Val Phe 50 Val Tyr 55 Val Cys 192 Val His 84 Val Gln 96 Val Asn 133 Val Lys 97 Val Asp 152
Val Glu 121 Val Met 21 Val Trp 88
Gly Ile 135 Gly Phe 153 Gly Tyr 147 Gly Cys 159 Gly His 98 Gly Gln 87 Gly Asn 80 Gly Lys 127 Gly Asp 94 Gly Glu 98
Gly Met 127 Gly Trp 184
Ile Phe 21 Ile Tyr 33 Ile Cys 198 Ile His 94 Ile Gln 109 Ile Asn 149 Ile Lys 102 Ile Asp 168 Ile Glu 134 Ile Met 10
Ile Trp 61
Phe Tyr 22 Phe Cys 205 Phe His 100 Phe Gln 116 Phe Asn 158 Phe Lys 102 Phe Asp 177 Phe Glu 140 Phe Met 28 Phe Trp 40
Tyr Cys 194 Tyr His 83 Tyr Gln 99 Tyr Asn 143 Tyr Lys 85 Tyr Asp 160 Tyr Glu 122 Tyr Met 36 Tyr Trp 37
Cys His 174 Cys Gln 154 Cys Asn 139 Cys Lys 202 Cys Asp 154 Cys Glu 170 Cys Met 196 Cys Trp 215
His Gln 24 His Asn 68 His Lys 32 His Asp 81 His Glu 40 His Met 87 His Trp 115
Gln Asn 46 Gln Lys 53 Gln Asp 61 Gln Glu 29 Gln Met 101 Gln Trp 130
Asn Lys 94 Asn Asp 23 Asn Glu 42 Asn Met 142 Asn Trp 174
Lys Asp 101 Lys Glu 56 Lys Met 95 Lys Trp 110
Asp Glu 45 Asp Met 160 Asp Trp 181
Glu Met 126 Glu Trp 152
Met Trp 67
"""
GRANTHAM = {}
_t = _G.split()
for i in range(0, len(_t), 3):
    a, b, d = _t[i], _t[i + 1], int(_t[i + 2])
    GRANTHAM[(a, b)] = GRANTHAM[(b, a)] = d
assert len(GRANTHAM) == 380, len(GRANTHAM)


def grantham(a, b):
    if a == b:
        return 0
    return GRANTHAM.get((a, b))
