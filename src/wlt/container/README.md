# Container

## Index

The following types are introduced in `index.hpp`:

- `index::Int` is a one-dimensional index;
- `index::Vector` is a multidimensional index;
- `Level` is the level of mesh resolution.

## Index order

There are many ways to map a multidimensional index to a one-dimensional index. They depend on the
[index ordering algorithm](https://en.wikipedia.org/wiki/Row-_and_column-major_order). The concept
`IndexOrder` defines an interface for various mappings. Typical usage is shown in the following two
files:

1. File `tree.hpp`

```c++
#include "wlt/container/index_order.hpp" // for IndexOrder

template<int dim, template<int> class Order>
    requires wlt::IndexOrder<Order<dim>>
class Tree {
    ...
};
```

2. File `tree.cpp`

```c++
#include "wlt/container/index_order/lexical.hpp" // for Lexical

template class Tree<1, wlt::index_order::Lexical>;
```
