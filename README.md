# DynaFibersHI

ビーズをつないだ棒状粒子のブラウン動力学シミュレーション。Fortran のソースと標準入力は [DynaColloids](DynaColloids/) にある。従来の入力では棒内と棒間の両方の流体相互作用（HI）が有効になる。

## 再現性を確認する

Linux、Bash、GNU Make、GNU Fortran と Python 3.10 以降を使用する。リポジトリのルートで実行する。

```bash
python3 -m pip install -r reproduction/requirements.txt
python3 reproduction/verify.py
```

短時間試験は Fortran を一時ディレクトリでコンパイルし、棒間 HI の切り替えと解析処理を検査する。続いて乱数 seed を固定し、希薄系の Pe = 10³ の5試行と Pe = 10⁴ の1試行を初期状態から積分する。配向・反転頻度・応力を [試行別の参照値](reproduction/results/replicas.csv) と照合し、Fig. 1(a) と Fig. 2(c) の該当条件、同一棒の反転間隔を検査する。合格時は `PASS quick reproduction` を表示し、数値不一致や計算失敗時は非ゼロで終了する。

さらに検証する場合、以下のどちらかを選ぶ。出力先には未作成のディレクトリを指定する。

```bash
# 高せん断・棒120本で HI、棒内 HI のみ、FD の3条件を再計算して照合
bash reproduction/intrarod/reproduce.sh /tmp/rod-hi

# 基準59試行、刻み幅15試行、論文図109試行、棒内 HI のみの1試行を通して再計算
python3 reproduction/verify.py --full /tmp/rod-full -j 4
```

全試験は数時間以上かかる。出力先の `intra/all_modes.csv` に3条件の比較が残る。各段階で参照表と照合し、全試験では新たに計算した基準値を図の集計に使う。比較時の浮動小数点の許容差は一般の表で相対 10⁻⁸、絶対 10⁻¹⁰。[120本の対照試験](reproduction/intrarod/README.md) は反転数とステップ数の完全一致も要求する。CPU、コンパイラ、ライブラリの違いで長時間の軌跡が変わりうる。これは同一条件で数値を再生成できるかの検査で、論文との一致や統計的な収束は各報告に分けて記載した。

## HI の切り替え

[DynaColloids/input.txt](DynaColloids/input.txt) の `&rods_paramaters` 内で設定する。既存の入力で `interrod_hi` を省略した場合は `.true.` になる。接触力には別の近傍リストが使われる。

|条件|hydrodynamic|interrod_hi|棒内 HI|棒間 HI|接触力|
|---|---|---|---|---|---|
|HI|.true.|.true.|あり|打切り距離以内|あり|
|INTRA|.true.|.false.|あり|なし|あり|
|FD|.false.|任意|なし|なし|あり|

棒間の HI だけを切る場合は次の3行を指定する。既存の `hydrodynamic` と `BD_method` はそのまま使い、`interrod_hi` を追加すればよい。

```fortran
hydrodynamic = .true.
interrod_hi = .false.
BD_method = 1
```

コンパイルは `make -C DynaColloids -j1`。出力を分けるため実行先に入力をコピーし、そのディレクトリから実行ファイルを起動する。短い動作試験は `python3 reproduction/intrarod/test_intrarod.py`。GNU Fortran、GNU Make、Python 3.10 以降を使用。

## 検証と論文比較

- [棒内 HI だけを残す試験と120本での比較](reproduction/intrarod/README.md)
- [Fig. 2(c)、1(a)、2(e) の原図と再計算の比較](reproduction/panels/results/report.md) と [再現手順](reproduction/panels/README.md)
- [高せん断での時間刻み検証](reproduction/timestep/results/report.md)
- [配向・反転頻度・応力の検証](reproduction/results/report.md) と [実行手順](reproduction/README.md)

原論文は Cunha ほか、[Hydrodynamic cascade drives tumbling in sheared colloidal rod suspensions](https://arxiv.org/abs/2605.16723v1)。計算コードの基点は `806292e`。大容量の軌跡と実行ログは計算先に生成し、Git には手順、比較図、数値照合や解析に使う表を収録した。
