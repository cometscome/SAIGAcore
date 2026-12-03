# Tensor-network profile（設計中）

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

現時点ではprofile契約の設計段階で、実装済みと主張しない。先にCartesian例で
Coreのversion/effect/reverse scheduleを固定し、その同じCoreがテンソル例を
無理なく表せることを次のvertical sliceで検証する。
