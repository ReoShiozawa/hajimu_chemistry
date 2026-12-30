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
    demo=(root/"examples/workflow.jp").read_text(encoding="utf8")
    assert run(demo.split("\n",1)[1])==["[0, 4, 16]", "[[Ar, 3, 0, 0]]", "1"]
    result=run("""
var xyz=[["C",9,3,2],["O",1,3,2]]
var cell=[10,6,7]
print(P["periodic_distance_matrix"](xyz,cell)==[[0,2],[2,0]])
var pairs=P["periodic_neighbor_pairs"](xyz,2,cell)
print(pairs==[[0,1,2]] and xyz[pairs[0][0]][0]=="C")
print(P["wrap_xyz"]([["C",-21,6,9]],cell)==[["C",9,0,2]])
var coords=[["C",1,0,0],["C",-1,0,0]]
var moved=P["translate_xyz"](coords,[1,1,1])
print(P["center_xyz"](moved)==coords)
var rotated=P["rotate_xyz"](moved,[0,0,2],90,[1,1,1])
print(abs(rotated[0][1]-1)<0.0000001 and abs(rotated[0][2]-2)<0.0000001)
print(P["gyration_tensor"](coords)==[[1,0,0],[0,0,0],[0,0,0]])
var inertia=P["inertia_tensor"](moved)
print(inertia[0][0]==0 and abs(inertia[1][1]-2*P["element"]("C")[1])<0.0000001)
var frames=P["unwrap_trajectory"]([xyz,[["C",1,3,2],["O",9,3,2]],xyz],cell)
print(frames[1]==[["C",11,3,2],["O",-1,3,2]])
print(P["mean_square_displacement"](frames)==[0,4,0])
print(P["平均二乗変位"]([coords,moved])==[0,3])
""")
    assert result==["真"]*10,result
    reject(['["軌跡連結"]([[["C",0,0,0]],[["C",5,0,0]]],[10,10,10])',
            '["平均二乗変位"]([[["C",0,0,0]],[["O",1,0,0]]])',
            '["慣性テンソル"]([["Og",1,2,3]])','["セル内移動"]([["H",0,0,0]],[1,0,1])',
            '["座標回転"]([["C",0,0,0]],[0,0,0],40,[0,0,0])',
            '["座標平行移動"]([["C",1,0,0]],[100000000,0,0])',
            '["周期近接原子対"]([["C",0,0,0]],0,[1,1,1])',
            '["周期距離行列"]([["C",0,0,0]],[1,1])'])
    demo=(root/"examples/advanced.jp").read_text(encoding="utf8")
    lines=run(demo.replace('取り込む "./hajimu_chemistry.hjp" として C','').replace('C[','P['))
    assert len(lines)==3 and lines[2]=='[[0, 1, 1.16], [1, 2, 1.16]]',lines
    result=run("""
print(P["実験式"]("C6H12O6")=="CH2O")
print(P["empirical_formula"]("Ca(OH)2")=="CaH2O2")
var r=P["物質量収支"](["H2","O2"],["H2O"],[6,2])
print(r==[[2,1,2],2,[1],[4,2],[2,0],[4]])
print(P["reaction_moles"](["H2","O2"],["H2O"],[2,1])[2]==[0,1])
print(P["reaction_moles"](["H2","O2"],["H2O"],[0,1])[5]==[0])
var g=P["reaction_grams"](["H2","O2"],["H2O"],[4.032,40])
print(abs(g[5][0]-36.03)<0.00000001)
print(abs(g[4][1]-8.002)<0.00000001)
var coords=[["O",0,0,0],["H",1,0,0],["H",0,1,0]]
print(P["neighbor_pairs"](coords,1)==[[0,1,1],[0,2,1]])
print(P["近接原子対"](coords,0.5)==[])
print(P["distance_matrix"](coords)[1][2]==sqrt(2))
""")
    assert result==["真"]*10,result
    reject(['["実験式"]("")','["reaction_moles"](["CaCO3"],["CaO","CO2"],[])',
            '["質量収支"](["CaCO3"],["CaO","CO2"],[-1])',
            '["reaction_grams"](["Og"],["Og"],[1])',
            '["neighbor_pairs"]([["C",0,0,0]],0)','["距離行列"]([])'])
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
    result=run("""
var ref=[["C",0,0,0],["O",1,0,0],["N",0,2,0],["H",0,0,3]]
var shifted=[["C",5,2,3],["O",5,3,3],["N",5,2,5],["H",8,2,3]]
var mirror=[["C",0,0,0],["O",1,0,0],["N",0,2,0],["H",0,0,-3]]
print(P["構造偏差"](ref,shifted)<0.000000001)
var aligned=P["align_xyz"](ref,shifted)
print(abs(aligned[3][3]-3)<0.000000001)
print(P["構造重ね合わせ"](ref,shifted)==aligned)
print(shifted[0][1]==5)
print(P["aligned_rmsd"](ref,mirror)>0.1)
print(P["aligned_rmsd"]([["H",0,0,0]],[["H",1,2,3]])==0)
var a=[["H",-1,0,0],["H",1,0,0]]
var b=[["H",0,2,0],["H",0,-2,0]]
var f=P["軌跡揺らぎ"](a,[a,b])
print(abs(f[0][1]-1)<0.000000001)
print(abs(f[1][0]-0.5)<0.000000001)
print(f==P["trajectory_fluctuations"](a,[a,b]))
print(P["aligned_rmsd"](a,[["H",1,0,0],["H",-1,0,0]])<0.000000001)
""")
    assert result==["真"]*10,result
    reject(['["aligned_rmsd"]([["H",0,0,0]],[["He",0,0,0]])',
            '["構造重ね合わせ"]([["H",0,0,0]],[])',
            '["軌跡揺らぎ"]([["C",1,1,1]],[])',
            '["trajectory_fluctuations"]([["C",1,1,1]],[[["H",1,1,1]]])'])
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
