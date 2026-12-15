        // Visit the same partitions once without propagating probabilities.
        auto out = std::fopen("work/joint/joint-widths.csv", "w");
        if (!out)
            throw std::invalid_argument("missing output directory");
        std::fprintf(out, "tiles,slots,events,mean_active,max_active,mean_groups,max_groups,history_bytes_per_lane,checkpoint_bytes\n");
        size_t active_sum = 0, group_sum = 0, max_a = 0, max_g = 0, records = 0;
        for (int t = 0; t < nt; t++) {
            move(cuts[t]);
            partition(cuts[t], cuts[t + 1]);
            active_sum += active.size();
            group_sum += core.size();
            max_a = std::max(max_a, active.size());
            max_g = std::max(max_g, core.size());
            records += core.size() * (cuts[t + 1] - cuts[t]);
            for (int u : fixed)
                group[u] = -1;
            for (int u : core)
                group[u] = -1;
        }
        std::fprintf(out, "%d,%d,%d,%.5f,%zu,%.5f,%zu,%zu,%zu\n", nt, slots,
            z.events, double(active_sum)/nt, max_a, double(group_sum)/nt,
            max_g, records * sizeof(double), max_a * slots * sizeof(V));
        std::fclose(out);
        logp = 0;
        return;
