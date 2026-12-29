"""一時作業ディレクトリで実際のはじむ本体を使う。"""
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
exe = Path(sys.argv[1]).resolve()
plugin = (root / ("hajimu_chemistry" + ".hjp")).as_posix()

def run(source):
    path = work / "test.jp"
    path.write_text(f'取り込む "{plugin}" として P\n' + source, encoding="utf8")
    result = subprocess.run([exe, path], cwd=work, text=True, capture_output=True, timeout=30)
    assert result.returncode == 0, (result.stdout, result.stderr)
    return result.stdout.strip().splitlines()

def reject(calls):
    checks = []
    for call in calls:
        checks.append(f'print(is_null(P{call}))')
        checks.append('print(P["last_error"]() != "")')
    results = run("\n".join(checks))
    assert results == ["真"] * len(checks), list(zip(checks, results))

with tempfile.TemporaryDirectory() as temp:
    work = Path(temp)
    result = run("""
print(P["元素情報"]("Og"))
print(P["element"]("Fe"))
print(P["hill_formula"]("CH3COOH"))
print(P["組成式"]("K4[Fe(CN)6]"))
print(P["composition"]("CuSO4·5H2O")==P["原子数"]("CuSO4.5H2O"))
print(P["反応係数"](["Fe","O2"],["Fe2O3"]))
print(P["balance"](["C2H6","O2"],["CO2","H2O"]))
print(abs(P["質量"]("H2O",2)-36.03)<0.000001)
print(abs(P["moles"]("H2O",36.03)-2)<0.000001)
print(abs(P["質量百分率"]("H2O")[0][1]-11.190674)<0.00001)
print(P["分子特徴量"](["CH4","C2H6"],["C","H"])[1][3]==2)
var g=[["C",0,1,0],["C",0,0,0],["C",1,0,0],["C",1,0,1]]
print(P["座標保存"](g,"分子.xyz"))
print(P["read_xyz"]("分子.xyz")==g)
print(P["分子式"](g)=="C4")
print(P["distance"](g,0,1)==1)
print(P["angle"](g,0,1,2)==90)
print(P["二面角"](g,0,1,2,3)==90)
print(P["center_of_mass"](g)==[0.5,0.25,0.25])
print(abs(P["慣性半径"](g)-sqrt(0.625))<0.0000001)
""")
    assert result == ["[118, null]", "[26, 55.845]", "C2H4O2", "C6FeK4N6", "真",
                      "[4, 3, 2]", "[2, 7, 4, 6]"] + ["真"] * 12, result
    (work/"bad.xyz").write_text("2\ncomment\nC 0 0 0\n")
    (work/"joined.xyz").write_text("1\ncomment\nC 1-2+3\n")
    (work/"changed.xyz").write_text("1\na\nC 0 0 0\n1\nb\nO 0 0 0\n")
    assert run("""
var firstFrame=[["C",0,0,0],["H",9,0,0]]
var secondFrame=[["C",0,0,0],["H",-21,0,0]]
print(P["軌跡保存"]([firstFrame,secondFrame],"trace.xyz"))
print(P["read_trajectory"]("trace.xyz")==[firstFrame,secondFrame])
print(P["周期距離"](firstFrame,0,1,[10,10,10])==1)
print(P["periodic_distance"](secondFrame,0,1,[10,10,10])==1)
""")==["真"]*4
    original=(work/"trace.xyz").read_bytes()
    reject(['["read_xyz"]("joined.xyz")','["read_xyz"]("trace.xyz")','["軌跡読込"]("changed.xyz")',
            '["write_trajectory"]([[["C",0,0,0]],[["O",0,0,0]]],"trace.xyz")',
            '["periodic_distance"]([["H",0,0,0]],0,0,[0,1,1])'])
    assert original==(work/"trace.xyz").read_bytes()
    reject(['["molar_mass"]("' + formula + '")' for formula in
            ["", ".", "Xx", "Og", "C0", "(H2O]", "C..H", "H1000001", "(C1000000)10000",
             "H+", "H2O·", "()" , "("*25 + "C" + ")"*25]] + [
        '["balance"](["C"],["H"])', '["balance"](["H2","O2"],["H2O","H2O2"])',
        '["balance"](["H2","O2"],["H2"])', '["座標読込"]("bad.xyz")',
        '["結合角"]([["C",0,0,0]],0,0,0)', '["grams"]("H",-1)',
        '["descriptors"](["O2"],["O","O"])'])
print("PASS chemistry: formula, stoichiometry, geometry, invalid inputs")
