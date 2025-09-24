## 概要

ahc003の解説用コード

### ソースコードの場所

```bash
thunder/
├── lib/
│   └── matrix.cpp   # 行列演算用ライブラリ
└── ahc003_mcmc.cpp  # メインのコード
```

### 分割コンパイルツールの実行

sample_skip_beam_hash.cpp or sample_skip_beam_nohash.cppを参考に問題固有のコードを書き、以下のコマンドを打つ

```bash
./compile.sh ahc003_mcmc
```

すると、
`thunder/combined/combined_ahc003_mcmc.cpp`と`build/a.out`ができる。
`thunder/combined/combined_ahc003_mcmc.cpp`は1ファイルで動く状態なので、そのままAtCoderに提出できる。
`build/a.out`
