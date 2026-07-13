# Node store

## Efficiency criterion

`EfficiencyCriterion<OrthNodeStore>` is an abstract class template compliant with
`util::create<T>()` from `util/factory.hpp`. It is used to select an algorithm that evaluates node
storage efficiency. The following criteria are implemented:

- `AlwaysInefficient` assumes that storage is always inefficient.
- `MaxRedundantFraction` compares the fraction of redundant nodes in the container with the given
  threshold.
