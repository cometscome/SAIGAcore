# Tensor-network profile（限定的な実装例あり）

Tensor-network profileは、SAIGA Coreへテンソル固有の意味を入れずに、次を提供する。

- 名前だけでなく同一性を持つtensor indexと、その向き・extent・sector
- tensorの分割と各rankの所有範囲
- contraction、permutation、reshape、redistributionの領域契約
- SVD/QR/eigensolverの数値方針と、縮退・切り捨て点での微分規約
- 分散転送のforwardとtranspose
- contraction path、workspace、checkpointのbackend固有方針

最初のconformance例は、2テンソルの局所縮約、MPI redistribution、局所SVD、
scalar reductionを候補とする。Coreからは格子例と同じ
`LocalRegion -> TransferNode -> LocalRegion -> ReductionNode` に見える。

全体のprofileは設計段階。
[分散縮約profile](../../spec/profiles/distributed-tensor-contraction-v0.md)は、
固定配置の再配置、分散行列積、大域損失の微分に必要な一般契約を整理する。
[C++/Enzyme binding](../../spec/bindings/cpp-enzyme.md)はABIと検証の指針であり、
特定ソフトウェアの対応実績や実装を含まない。Region Programは必須ではない。
SVD、縮退・切り捨て、複素数、一般的なobject APIは別の対応範囲を定める。
