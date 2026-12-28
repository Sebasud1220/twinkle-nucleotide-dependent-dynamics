"""Single source of truth for residue definitions, colours and paths (UniProt Q96RR1 numbering)."""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
FIRST, LAST = 32, 684
AF3_OFFSET = 31            # AF3 label_seq_id 1 == residue 32
LC_OFFSET = -120           # Lates calcarifer 8E2L residue = human + LC_OFFSET (E325 <-> E445)
REGIONS = {                # boundaries from manuscript Fig. 1a
    "ZBD": (32, 170), "RPD": (171, 360), "linker": (361, 384),
    "helicase": (385, 622), "cap": (623, 632), "tail": (633, 684)}
WALKER_A = (415, 423)      # GPTGSGKTT
E_CAT = 445                # catalytic Glu (8E2L carries E325Q = human E445Q)
WALKER_B_D = 516
ARG_FINGER = 609           # trans
MOTOR = (385, 622)
CORE_EXCL = [(415, 423), (441, 449), (513, 518), (604, 610)]   # manuscript superposition exclusions
CORE = [r for r in range(360, 611) if not any(a <= r <= b for a, b in CORE_EXCL)]
NTP = {"ATP": "ATP", "UTP": "UTP", "CTP": "CTP", "dGTP": "DGT"}
CONDITIONS = ["Apo", "ATP", "UTP", "CTP", "dGTP"]
COLORS = {"GTP": "#008569", "ATP": "#1266AF", "UTP": "#BC4507", "CTP": "#855597", "dGTP": "#73BFB0", "Apo": "#8C8C8C"}      # same palette as every paper figure
REGION_COLORS = {"ZBD": "#77B6C8", "RPD": "#45778D", "linker": "#CAD4E0", "helicase": "#F5DF92", "cap": "#96B218", "tail": "#E48A7A"}
VARIANTS = {               # deletion constructs (manuscript Fig. 1a), human Q96RR1 numbering
    "ΔZBD": [(32, 170)], "Δcap": [(623, 632)], "Δtail": [(633, 684)], "ΔCTT": [(623, 684)]}   # both C-terminal constructs keep N622 and cut from K623 (annotation checked 26 Dec 2026)
VARIANT_COLORS = {"WT": "#141B41", "ΔZBD": "#77B6C8", "Δcap": "#96B218", "Δtail": "#E48A7A", "ΔCTT": "#855597"}
AA_MASS = {"A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388, "E": 129.1155, "Q": 128.1307,
           "G": 57.0519, "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766,
           "P": 97.1167, "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326}      # average residue masses, Da
