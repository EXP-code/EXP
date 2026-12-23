#include "../src/GpuAssignment.H"

#include <algorithm>
#include <iostream>

using exp_gpu::assign;
using exp_gpu::Visibility;
using Selection = std::vector<std::string>;

// Test the GPU assignment algorithm against a variety of cases, including
// all possible placements for four ranks and three GPUs.
//
// Returns 0 on success, 1 on failure.
//
int main()
{
  // Test a few simple cases to ensure that the algorithm behaves as expected.
  const Visibility pool(4, {"A", "B"});
  if (assign({{"A"}, {"A"}}, true) != Selection{"A", "A"} ||
      !assign({{"A"}, {"A"}}, false).empty() ||
      assign({{"A", "B"}, {"A"}}, true) != Selection{"B", "A"} ||
      !assign(pool, false).empty() ||
      assign(pool, true) != Selection{"A", "B", "A", "B"} ||
      assign({{"A"}, {"B"}}, false) != Selection{"A", "B"} ||
      assign({{"A", "B"}, {"B", "C"}, {"A"}}, false) != Selection{"B", "C", "A"} ||
      assign({{"B", "A"}, {"A", "B"}}, false) != Selection{"B", "A"} ||
      !assign({{"A"}, {}}, true).empty()) return 1;

  // Compare against all possible placements for four ranks and three
  // GPUs, including cases where only a subset of ranks must share.
  const Selection ids{"A", "B", "C"};
  for (int layout = 0; layout < 7*7*7*7; ++layout) {
    Visibility visible(4);
    int code = layout;
    for (auto& list : visible) {
      int mask = 1 + code % 7;
      code /= 7;
      for (int i = 0; i < 3; ++i)
        if (mask & (1 << i)) list.push_back(ids[i]);
    }
    for (int n = 4; n >= 1; --n) {
      visible.resize(n);
      int minimum = n;
      std::map<std::string, int> load;
      auto search = [&](auto& self, int rank, int peak) -> void {
        if (rank == n) {
          minimum = std::min(minimum, peak);
          return;
        }
        for (const auto& id : visible[rank]) {
          self(self, rank + 1, std::max(peak, ++load[id]));
          --load[id];
        }
      };
      search(search, 0, 0);
      for (bool share : {false, true}) {
        auto result = assign(visible, share);
        if (!share && minimum > 1) {
          if (!result.empty()) return 1;
          continue;
        }
        if (result.size() != visible.size()) return 1;
        load.clear();
        for (int i = 0; i < n; ++i) {
          const auto& list = visible[i];
          if (std::find(list.begin(), list.end(), result[i]) == list.end() ||
              ++load[result[i]] > minimum) {
            std::cerr << "Invalid assignment for layout " << layout << ", ranks " << n << '\n';
            return 1;
          }
        }
      }
    }
  }

  return 0;
}
