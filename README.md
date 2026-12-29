# hajimu_chemistry

## 公式パッケージの導入

v0.1.1 の対象は macOS arm64、Linux x64（Ubuntu 24.04）、Windows x64（MSYS2 UCRT64）です。はじむ v1.6.0 を使用します。
新しいプロジェクトでは最初に `nihongo pkg init` を実行します。

```sh
nihongo pkg add hajimu_chemistry
```

はじむからは `取り込む "hajimu_chemistry" として P` で使用できます。
以下のビルド手順はソースから開発する場合のものです。

化学式の集計、反応式の係数決定、XYZ座標の幾何解析を行うはじむ用プラグイン。MIT。
各OSの C++17 コンパイラと Boost（ヘッダーのみ。Ubuntu は libboost-dev、Windows は MSYS2 UCRT64 の boost）で `make`。
別の場所のBoostは `make BOOST_PREFIX=/path/to/boost` と指定します。
このディレクトリで `../../../jp/nihongo examples/quickstart.jp` を実行。テストは `make test HAJIMU=/path/to/nihongo`（Python 3使用）。

```text
取り込む "./hajimu_chemistry.hjp" として C
表示(C["モル質量"]("H2O"))
表示(C["原子数"]("CuSO4·5H2O"))
表示(C["反応係数"](["Fe","O2"],["Fe2O3"]))
```

水は 18.015 g/mol。最後の結果 [4,3,2] は左辺の順に続けて右辺の係数を表します。

## 組成

Windows と Linux では Boost のヘッダーのみをビルド時に使用します
（mingw-w64-ucrt-x86_64-boost または libboost-dev）。実行時の Boost は不要です。

- 元素情報 / element(元素記号) → [原子番号,標準原子量]。118元素を認識。原子量は [CIAAW 2024 略表](https://ciaaw.org/abridged-atomic-weights.htm) の代表値を利用。未定義なら第2項が null で、質量が必要な計算は失敗します。区間や不確かさ、同位体組成の違いは扱いません。
- 組成式 / hill_formula(式) → Hill順の分子式。原子数 / composition(式)、質量百分率 / mass_percent(式) → [元素記号,値] の配列。括弧 () と []、水和物の区切り · または . に対応。半角数字・中性式が対象で、電荷や分数係数は非対応。
- モル質量 / molar_mass(式) → g/mol、物質量 / moles(式,g) → mol、質量 / grams(式,mol) → g。
- 反応係数 / balance(左辺の式配列,右辺の式配列) は原子数保存を有理数で解き、最小の正整数比を返します。各辺20項まで。解なし・比が一意でない場合はエラー。反応の実現性は判定しません。
- 分子特徴量 / descriptors(式配列,元素記号配列) → 各行 [モル質量,総原子数,水素以外の原子数,指定順の各元素数...]。100万セルまで。構造異性体は区別できません。学習の目的変数と一致する列は除いてください。

## 座標

座標読込 / read_xyz(パス)、座標保存 / write_xyz(座標,パス) は単一構造の XYZ（原子数、コメント行、各原子の4列）。座標は最大10万行の [[記号,x,y,z],...]。保存時に既存ファイルを置換します。

- 分子式 / xyz_formula(座標)、重心 / center_of_mass(座標)、慣性半径 / radius_of_gyration(座標) は質量を使う場合は標準原子量で重み付け。
- 原子間距離 / distance(座標,i,j) は入力と同じ長さ単位。結合角 / angle(座標,i,j,k) は j が頂点。二面角 / dihedral(座標,i,j,k,l) は符号付き。角度は度数法、添字は0始まり。これらは周期境界を考慮しません。
- 周期距離 / periodic_distance(座標,i,j,[Lx,Ly,Lz]) は直交セルの最小イメージ距離。セル長は座標と同じ単位の正数で指定します。
- 軌跡保存 / write_trajectory(座標の配列,パス) と 軌跡読込 / read_trajectory(パス) は連続したXYZ構造を扱います。元素列は全フレーム同一、合計10万原子・1万フレーム・読込16MiBまで。コメントは保存しません。不整合があれば全体を拒否します。
- 失敗時は null。次の操作前に エラー / last_error() または エラー情報 / error_info() で確認します。
