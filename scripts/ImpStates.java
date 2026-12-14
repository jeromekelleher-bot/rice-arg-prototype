// Experimental classpath override for Beagle 27Feb25.75f.
// Hold each chosen donor fixed along the entire chromosome.
package imp;

import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.Random;

public final class ImpStates {
    private final ImpData data;
    private final ImpIbs ibs;
    private final String mode = System.getProperty("panel", "full");

    public ImpStates(ImpIbs ibs) {
        this.ibs = ibs;
        data = ibs.impData();
        if (mode.equals("full") && maxStates() != data.nRefHaps()) {
            throw new IllegalArgumentException("Expected one state per reference haplotype");
        }
        System.err.println("Fixed panel " + mode);
    }

    public int maxStates() {
        return data.par().imp_states();
    }

    private int[] choose(int query) {
        int n = data.nRefHaps();
        int[] panel = new int[n];
        for (int i = 0; i < n; i++) panel[i] = i;
        if (mode.equals("full"))
            return panel;

        LinkedHashSet<Integer> pool = new LinkedHashSet<>();
        for (int s = 0; s < ibs.codedSteps().nSteps(); s++) {
            for (int id : ibs.ibsHaps(query, s)) pool.add(id);
        }
        int count = Math.min(maxStates(), pool.size());
        System.err.println("IBS " + query + " " + pool.size() + " " + count);
        if (count == 0)
            throw new IllegalStateException("Empty IBS pool");
        Random rng = new Random(73L + query);
        if (mode.equals("union")) {
            panel = pool.stream().mapToInt(Integer::intValue).toArray();
        } else if (mode.equals("nearest")) {
            // Rank by mismatch count across observed clusters. Random tie breaks.
            if (n > 65536)
                throw new IllegalArgumentException("Expected 16-bit donor IDs");
            long[] scores = new long[n];
            for (int h = 0; h < n; h++) {
                scores[h] = ((long) rng.nextInt(1 << 24) << 16) + h;
            }
            for (int site = 0; site < data.nClusters(); site++) {
                int observed = data.allele(site, n + query);
                for (int h = 0; h < n; h++) {
                    if (data.allele(site, h) != observed)
                        scores[h] += 1L << 40;
                }
            }
            Arrays.sort(scores);
            for (int h = 0; h < count; h++) panel[h] = (int) (scores[h] & 65535);
            return Arrays.copyOf(panel, count);
        } else if (!mode.equals("random")) {
            throw new IllegalArgumentException(mode);
        }
        for (int i = 0; i < count; i++) {
            int j = i + rng.nextInt(panel.length - i);
            int tmp = panel[i];
            panel[i] = panel[j];
            panel[j] = tmp;
        }
        return Arrays.copyOf(panel, count);
    }

    public int ibsStates(int query, int[][] donors, boolean[][] matches) {
        int[] panel = choose(query);
        if (mode.equals("union"))
            System.err.println("Panel " + query + " " + Arrays.toString(panel));
        for (int site = 0; site < data.nClusters(); site++) {
            int observed = data.allele(site, data.nRefHaps() + query);
            for (int h = 0; h < panel.length; h++) {
                donors[site][h] = panel[h];
                matches[site][h] = data.allele(site, panel[h]) == observed;
            }
        }
        return panel.length;
    }
}
