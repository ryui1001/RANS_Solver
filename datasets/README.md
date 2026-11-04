# 外部データ

[ベンチマーク台帳](benchmarks/README.md)に出典、利用条件、取得状況を記録する。
フォルダ名benchmarksはユーザー指定の綴り。原本はbenchmarks/<データセット>/に保存し、前処理生成物はresults/へ分離する。
論文PDFと要約・対応表はdatasets/knowledge/へ置く。

リポジトリルートで次を実行して原本を照合する。

```bash
sha256sum -c datasets/CHECKSUMS.sha256
```

制限付きデータは契約上許可された保存先・環境を優先し、このフォルダへ無条件に複製しない。
