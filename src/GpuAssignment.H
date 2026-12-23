#pragma once

#include <map>
#include <string>
#include <vector>

namespace exp_gpu {
using Visibility = std::vector<std::vector<std::string>>;

// Return one UUID per local rank, or an empty vector if placement fails.
inline std::vector<std::string> assign(const Visibility& visible, bool share)
{
  std::vector<std::string> selected(visible.size());
  std::map<std::string, std::size_t> load;
  for (std::size_t next = 0; next < visible.size(); ++next) {
    // Search alternating paths from this rank through GPUs and their
    // current owners. Only the last GPU on a path gains a user. Prefer
    // the least loaded endpoint, breaking ties by distance and CUDA order.
    std::vector<std::size_t> queue{next};
    std::map<std::string, std::size_t> parent;
    std::string best;
    for (std::size_t i = 0; i < queue.size(); ++i) {
      const auto rank = queue[i];
      for (const auto& uuid : visible[rank]) {
        if (!parent.emplace(uuid, rank).second) continue;
        if (best.empty() || load[uuid] < load[best]) best = uuid;
        if (load[best] == 0) break;
        for (std::size_t owner = 0; owner < next; ++owner)
          if (selected[owner] == uuid) queue.push_back(owner);
      }
      if (!best.empty() && load[best] == 0) break;
    }
    if (best.empty() || (!share && load[best] != 0)) return {};
    ++load[best];
    // Walk back to the new rank, whose previous selection is empty.
    while (!best.empty()) best.swap(selected[parent.at(best)]);
  }
  return selected;
}
}
