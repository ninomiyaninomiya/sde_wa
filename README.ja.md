# SDE_WA — 確率微分方程式の高次弱近似ライブラリ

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

このライブラリは 2011 年から 2023 年まで Google Sites で公開していました。この
リポジトリはそれを復元し、バグ修正、テスト、現代的なビルド環境を加えたものです。
API は、マニュアルに記載されている version 1.0 と互換です。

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
`d` 個の正規乱数)、NN では `double[2d]` です。すべての関数は `SDE_WA_SUCCESS` (0)
か、`sde_wa_errno.h` に定義されたエラーコードを返します。

`drift_corrector[i]` には $\partial V_i^j/\partial y^k$ を与えます。これが必要になるのは、
伊藤形式で NV や NN を使うときと、Stratonovich 形式で EM を使うときです。

## ドキュメント

マニュアル、チュートリアル、スライド(日本語版と英語版)の LaTeX ソースは
[`doc/manual`](doc/manual) にあります。マニュアルは CARF Working Paper CARF-F-274
(2011) としても公開されています。

## 引用

研究で使う場合は、使ったスキームの論文とこのライブラリを引用してください
([`CITATION.cff`](CITATION.cff) を参照)。

## ライセンス

Copyright (C) 2011–2026 Mariko Ninomiya and Syoiti Ninomiya.

[GNU Lesser General Public License version 2.1](LICENSE) のみ
(SPDX: `LGPL-2.1-only`)の下で配布します。
