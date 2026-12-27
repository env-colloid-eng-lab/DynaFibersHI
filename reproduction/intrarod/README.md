# 棒間の流体相互作用だけを切る対照計算

**棒内 HI は有効なまま、棒間 HI を除外できる。** 棒間の接触力、せん断、熱揺らぎは残る。120本の高せん断条件で、棒の両端が入れ替わった回数は棒間 HI ありで562回、棒内 HI だけで44回だった。1試行の対照比較で、個々の反転が隣の反転を引き起こすかは未検証。

## 設定と物理的な意味

[DynaColloids/input.txt](../../DynaColloids/input.txt) をコピーし、`&rods_paramaters` の中で次を指定する。既存の入力の `hydrodynamic` と `BD_method` はそのままでよい。

```fortran
hydrodynamic = .true.
interrod_hi = .false.
BD_method = 1
```

- `interrod_hi` の省略時は `.true.`。同じ棒の全ビーズ対に加え、従来どおり代表点間の距離が `Hr_ngb` 以下の棒も HI の対象になる。`hydrodynamic = .false.` なら両方の HI が外れる。
- [ngb_rods](../../DynaColloids/src/ngbbox_mod.f90) は棒間 HI が無効なら他の棒のリストを空にして戻る。同じ棒のビーズ対は `hydro_ngb_list` が独立に追加する。これにより RPY 移動度の異なる棒の間のブロックがゼロになり、他の棒の弾性力と乱数からの直接の寄与が外れる。近傍を使わない移動度ルーチンと加速版も同じ設定に従う。接触力は独立した `ngb` を参照する。
- [TEA 法](../../DynaColloids/src/hydrodynamic_mod.f90) の係数 β は全系の移動度から近似する。棒内の移動度が同一でも、β と規格化係数が変わるため棒内のブラウン変位の振幅は変化しうる。この比較は従来の TEA 法を維持したときの効果を測る。棒ごとに熱雑音を独立に再規格化する変更は加えていない。

## 論文の Fig. 2(c) と同じ高せん断条件での観測

[Cunha ほか、Fig. 2(c)](https://arxiv.org/pdf/2605.16723v1#page=3) のアスペクト比10、一辺3Lの箱、120本、nL³ = 4.44、HI 基準 Pe = 10⁶。棒内 HI のみの試行 I120p6 を追加し、棒間 HI ありの H120p6、HI なしの F120p6 と比較した。3条件の seed は5510、せん断速度は約192.1125、基準時間刻みは約4.18879×10⁻⁶。FD での Pe* は約1.207×10⁶。比較には共通の Dᵣ を使う。

主区間は3試行で共通に使える積算ひずみ150〜350。前回の論文図の集計区間は HI が90〜350、FD が150〜770なので、今回の値と直接は一致しない。境界は目標に達した最初のステップ。各条件1試行で、同じ seed でも変位と適応刻みは異なりうる。主区間で刻みを縮めたステップは HI と INTRA で0、FD で641。独立試行間の誤差は評価していない。

|条件|反転数（前半＋後半）|ρ/γ̇|ρ/Dᵣ|配向度 S|渦度方向 Qzz|
|---|---:|---:|---:|---:|---:|
|HI　棒内と棒間|297＋265|0.02342|23,417|0.675|0.180|
|INTRA　棒内のみ|18＋26|0.00183|1,833|0.970|0.016|
|FD　両方なし|8＋25|0.00138|1,375|0.974|0.014|

反転は pₓ ≥ 0.5 の領域と pₓ ≤ −0.5 の領域を一方から他方へ移ったときに数えた。回数を棒数と実測ひずみ幅で割った値が ρ/γ̇。[論文本文の符号変化を使う場合との違い](../panels/README.md)に注意。pₓpᵧ の負から正への変化数も別に集計し、Dᵣ で規格化した頻度を `sign_Dr` に記録した。INTRA は今回追加した独自の対照である。

**判断。** 棒間 HI を除くと反転頻度が約1/13に低下し、流れ方向の配向が強くなった。INTRA と FD の差は前半が18対8、後半が26対25。両者の頻度差が定常的に残るかは分からない。著者が提案した流体擾乱による反転の連鎖を調べるには、次に近接する棒の反転時刻の相関を、時刻をずらした対照と比較する。今回の平均頻度だけでは連鎖の有無を判断できない。

## 再現手順

同梱の計算結果は[共通区間と前後半の参照表](results/summary.csv)のみ。下記のコマンドはこのディレクトリで実行する。以前の軌跡やログは不要。Linux、Bash、GNU Fortran、GNU Make、Python 3.10 以降、NumPy、pandas、SciPy を使う。出力先は存在しないディレクトリを指定する。

```bash
# 短時間の実装検証
python3 test_intrarod.py

# INTRA のみを初期配置から再計算し、該当する3行を自動照合
bash reproduce.sh /tmp/intra-check --intra-only

# HI、INTRA、FD の全3条件を初めから再計算し、9行を自動照合
bash reproduce.sh /tmp/intra-all

# 再計算後、シミュレーションを再実行せずに集計と照合を行う場合
python3 compare.py /tmp/intra-check/runs --intra-only --check
python3 compare.py /tmp/intra-all/runs --check
```

[reproduce.sh](reproduce.sh) は [INTRA](intra.plan)、[HI](../panels/main.plan) の H120p6、[FD](../panels/fd.plan) の F120p6 のうち選んだ条件を実行する。出力先の `runs/条件名/` に入力とひずみ幅5ごとの積算値、`summary.csv` に再集計結果を保存する。[compare.py](compare.py) は条件名・seed・区間を照合し、行の不足や重複も検出する。`steps` と `flips` は整数で完全一致、その他の測定値は有限かつ絶対差が `max(10⁻¹², 10⁻¹⁰ × max(|再計算値|, |参照値|))` 以下なら合格とする。参照表は有効数字11桁に丸めている。合格時は標準エラーに `Summary check PASS` と行数が出る。不一致なら差のある欄を表示して終了コードを非ゼロにし、再計算した表は出力先に残す。

この照合は同じ計算環境での変更検出を目的とする。参照環境は x86-64、GNU Fortran 14.2.0、NumPy 2.3.5、pandas 2.2.3、SciPy 1.17.0。`-march=native` を使うため、CPU やコンパイラによる加算順序の差、乱数生成器の違いが、長時間の軌跡や反転数に影響しうる。別環境で不一致の場合はまず短時間の実装検証を確認する。物理的な再現性は、独立した複数の seed で平均とばらつきを評価する必要がある。

## 実装検証の内容

[probe.f90](probe.f90) は平行な4球の棒2本を中心間隔1.5aで置き、4対の接触がある配置で比較する。棒間 HI を切ると自己項を除く有向ビーズ対は56から24になり、棒内の移動度と接触力は一致した。一つのビーズだけに弾性力または乱数の単位入力を与えると、他方の棒の速度・ブラウン変位への寄与はゼロになった。棒内では両方の応答が残った。

既存の設定、明示的な有効化、棒1本、FD、棒間の近傍が空のときの比較も行う。加速版と従来版では、同じ状態から計算した TEA 係数、速度・変位を125ステップ照合した。長時間の軌跡一致は保証しない。

変更前の実行ファイルとの照合も行うには、リポジトリのルートで以下を実行する。過去のコミットがある Git 作業ツリーを使用する。

```bash
workdir=$(mktemp -d)
git archive 806292e DynaColloids | tar xf - -C "$workdir"
mkdir "$workdir/reproduction"
cp reproduction/build.py "$workdir/reproduction/"
python3 "$workdir/reproduction/build.py" "$workdir/before" original
python3 reproduction/intrarod/test_intrarod.py --baseline "$workdir/before"
python3 reproduction/check.py --bounds
```
