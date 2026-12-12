# SDE_WA — 確率微分方程式の高次弱近似ライブラリ

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24726476.svg)](https://doi.org/10.5281/zenodo.24726476)

[English README](README.md)

SDE_WA は、確率微分方程式

$$
dY_t = V_0(Y_t)\,dt + \sum_{i=1}^{d} V_i(Y_t)\circ dB^i_t
\qquad (\text{または伊藤形式})
$$

の高次弱近似スキームを実装した C ライブラリです。モンテカルロ法や準モンテカルロ法で
$E[f(Y_T)]$ を計算するのに使います。実装しているスキームは次の3つです。

| スキーム | 弱収束の次数 | 文献 |
|---|---|---|
| Euler–Maruyama (EM) | 1 | Kloeden–Platen (1999) |
| Ninomiya–Victoir (NV) | 2 | Ninomiya–Victoir (2008) |
| Ninomiya–Ninomiya (NN) | 2 | Ninomiya–Ninomiya (2009) |

NV と NN に現れる常微分方程式の流れ $\exp(sV)$ は、5次または7次の陽的 Runge–Kutta
法で計算します。NV では、閉じた形で分かっている厳密な流れを与えることもできます。
伊藤形式と Stratonovich 形式の両方に対応しています。$V_1,\dots,V_d$ の Jacobi 行列を
与えれば、ドリフトは自動的に変換されます。

このライブラリは 2011 年から 2023 年まで、Google Sites で `sde_wa.tar.gz` として
公開していました。このリポジトリはそれを version 1.1 として復元し、バグ修正、テスト、
現代的なビルド環境を加えたものです。version 1.0 からの変更点は
[CHANGELOG.md](CHANGELOG.md)(英語)と [doc/fixes-1.1.ja.org](doc/fixes-1.1.ja.org)
にあります。API は、マニュアルに記載されている version 1.0 と互換です。

## ビルド

必要なのは C99 コンパイラと数学ライブラリだけです。マニュアルのサンプルプログラムには
[GSL](https://www.gnu.org/software/gsl/) も必要です。

CMake を使う場合は次のとおりです。

```sh
cmake -S . -B build                     # サンプルは -DSDE_WA_BUILD_EXAMPLES=ON
cmake --build build
ctest --test-dir build
cmake --install build --prefix /usr/local
```

インストール後は、ほかの CMake プロジェクトから `find_package(sde_wa 1.1 REQUIRED)` と
ターゲット `sde_wa::sde_wa` で使えます。

Makefile を使う場合は次のとおりです。

```sh
make            # libsde_wa.a を生成
make check      # テストを実行
```

## 使い方

使い方の概要は [README.md](README.md#usage) を、完全なプログラムは
[`examples/quickstart.c`](examples/quickstart.c) を、API の詳細は
[`include/sde_wa.h`](include/sde_wa.h) を見てください。

1ステップ分の乱数入力は、EM では `double[d]`、NV では `RV_NV`(公平なコイン1枚と
`d` 個の正規乱数)、NN では `double[2d]` です。型付きの関数 `next_SDE_WA_EM`、
`next_SDE_WA_NV`、`next_SDE_WA_NN` は、入力の型がアルゴリズムと合っているかを
検査します。version 1.0 の `next_SDE_WA(..., void *rv)` もそのまま使えます。

すべての関数は `SDE_WA_SUCCESS` (0) か、`sde_wa_errno.h` に定義されたエラーコード
を返します。エラーのときは出力を変更しません。

- `SDE_WA_EINVAL`:引数が不正か、必要な関数が設定されていない。
- `SDE_WA_EVF`:利用者の関数が非0を返した。弱近似スキームは状態を SDE の定義域内に
  保つとは限らないので、`y` が定義域外(例:分散が負)のときには、ベクトル場が非0を
  返すようにしてください。
- `SDE_WA_ENONFINITE`:入力か結果に NaN または無限大が含まれる。既定では、各ステップの
  入力と結果を検査します。`set_SDE_WA_fp_check(sl, SDE_WA_FP_CHECK_ALL)` にすると
  利用者関数の評価ごとにも検査し、`SDE_WA_FP_CHECK_NONE` にすると検査をしません。
  `-ffast-math` でコンパイルすると、この検査は働きません。

`SDE_WA_SLTN` は作業用配列を持つので、スレッドごとに別のものを使ってください。

`drift_corrector[i]` には $\partial V_i^j/\partial y^k$ を与えます。これが必要になるのは、
伊藤形式で NV や NN を使うときと、Stratonovich 形式で EM を使うときです。

## Python

cffi と NumPy による Python バインディングの試作版が [`python/`](python) にあります。
使い方は [`python/README.ja.md`](python/README.ja.md) を見てください。ベクトル場は
Python の関数、実行時にコンパイルする C ソース、`numba.cfunc` のいずれでも与えられます。

```sh
pip install .
```

## ドキュメント

マニュアル、チュートリアル、スライド(日本語版と英語版)の LaTeX ソースは
[`doc/manual`](doc/manual) にあります。マニュアルは CARF Working Paper CARF-F-274
(2011) としても公開されています。

## 引用

研究で使う場合は、使ったスキームの論文とこのライブラリを引用してください
([`CITATION.cff`](CITATION.cff) を参照)。

- S. Ninomiya and N. Victoir, Weak approximation of stochastic differential
  equations and application to derivative pricing, *Applied Mathematical
  Finance* 15(2) (2008) 107–121. doi:10.1080/13504860701413958
- M. Ninomiya and S. Ninomiya, A new higher-order weak approximation scheme
  for stochastic differential equations and the Runge–Kutta method,
  *Finance and Stochastics* 13(3) (2009) 415–443. doi:10.1007/s00780-009-0101-4
- M. Ninomiya, SDE Weak Approximation Library (SDE_WA) (version 1.0),
  CARF Working Paper CARF-F-274, The University of Tokyo (2011).
- M. Ninomiya and S. Ninomiya, SDE_WA: SDE Weak Approximation Library,
  Zenodo, doi:10.5281/zenodo.24726476.

最後の DOI はすべての版をまとめて指し、常に最新の版に解決されます。版ごとの DOI もあります。

## ライセンス

Copyright (C) 2011–2026 Mariko Ninomiya and Syoiti Ninomiya.

コード(ライブラリ、テスト、サンプル、`doc/manual` のサンプルプログラム)は
[GNU Lesser General Public License version 2.1](LICENSE) のみ(SPDX: `LGPL-2.1-only`)
の下で配布します。マニュアルなど `doc/` の文書の本文と図は
[CC BY 4.0](LICENSES/CC-BY-4.0.txt) で配布します。詳しくは
[`doc/manual/LICENSE.md`](doc/manual/LICENSE.md) と [`REUSE.toml`](REUSE.toml) を見てください。

なお、マニュアルのサンプルプログラムが使う GSL は GNU General Public License で
配布されており、GSL とリンクしたプログラムを配布するときには、その条件がかかります。
