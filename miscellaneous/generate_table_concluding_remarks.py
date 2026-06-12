from math import log2, e

zeta = 1 - e**(-1.0 * 13.0 / 12.0)

def supersearcher4(prob):
    return (1/prob - 0.5)* 42.96


params = [
    [254.0, 382.0, 510.0],
    [254.0, 389.0, 519.0],
    [251.0, 383.0, 505.0],
    [254.0, 413.0, 508.0],
    [258.0, 386.0, 515.0],
    [254.0],
    [251.0, 383.0, 505.0],
]

constants = [58.0, 63.1, 69.1]

def label(scheme, cite, rows, breakline=True):
    output = ''
    if breakline:
        output += "\\\\ \\midrule\n"
    else:
        output += "\\midrule\n"
    output += f"\\multirow{{{rows}}}{{*}}{{\n"
    output += "\\begin{tabular}{C}\n"
    output += f"{scheme} \\\\\n"
    output += f"\\cite{{{cite}}}\n"
    output += "\\end{tabular}\n"
    output += "}"
    return output

schemes = ['$\\SQIsign$ v1.0',
           '$\\SQIsignHD$',
           '$\\SQIsignToDWest$',
           '$\\SQIPrime$',
           '$\\SQIsignToDEast$',
           '$\\ApresSQI$',
           '$\\SQIsign$ v2.0',
           ]
cites = ['NIST:SQISIGN:ROUND1',
         'EC:DLRW24',
         'AC:BDDLMP24',
         'AC:DupFou24',
         'AC:NOCCIL24',
         'EC:SEMR24',
         'NIST:SQISIGN:ROUND2',
        ]

j = -1
breakline = True
for bits in params:
    j += 1
    i = -1
    print(f'{label(schemes[j], cites[j], len(bits), breakline=breakline)}')
    breakline = False
    for b in bits:
        i += 1
        supersolver   = b / 2.0 + log2(constants[i])

        supersolver = [supersolver]
        supersolver_columns = []

        for security in supersolver:
            supersolver_columns.append(f'{security:.1f}')

        supersearcher = [b / 2.0 + log2(gamma) for gamma in [supersearcher4(zeta), supersearcher4(0.8), supersearcher4(0.9), supersearcher4(1.0)]]
        supersearcher_minimum = min(supersearcher)
        supersearcher_columns = []

        for security in supersearcher:
            supersearcher_columns.append(f'{{\\bf {security:.1f} }}')

        print(f'& {b} & {supersolver_columns[0]} & {supersearcher_columns[0]} & {supersearcher_columns[1]} & {supersearcher_columns[2]} & {supersearcher_columns[3]} \\\\')

print('\\bottomrule')
    

