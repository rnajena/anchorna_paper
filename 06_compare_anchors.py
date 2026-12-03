from anchorna import read_anchors
from anchorna.util import fts2anchors
from sugar import read, read_fts
from statistics import median



def convert_ms4_anchors(fname):
    seqids = read('comparison/pesti.gff').ids
    gff = ['##gff-version 3\n#AnchoRNA-like file with ms4 anchors\n#no_cds\n']
    with open(fname) as f:
        data = f.read()
    i = 0
    for anchor_data in data.split('>'):
        if anchor_data.strip() == '':
            continue
        t = 'anchor'
        j = 0
        for line in anchor_data.splitlines():
            if line.strip() == '' or line.strip().startswith('A'):
                continue
            seqno, pos, word = line.split()
            seqno = int(seqno[1:-1])
            pos = int(pos[:-1])
            word = word.replace('_', '')
            score = 5 * len(word)
            gff.append(f'{seqids[j]}\tms4\t{t}\t{pos}\t{pos+len(word)-1}\t{score}\t+\t.\tName=A{i:02d};word={word}\n')
            t = 'fluke'
            j += 1
        i += 1
    with open(fname.split('.')[0] + '_ms4_anchors.gff', 'w') as f:
        f.write(''.join(gff))


def convert_murasaki_anchors(fname, cds=False):
    if cds:
        comments = []
        read_fts('comparison/anchors50.gff', comments=comments)
        gff = [comment + '\n' for comment in comments]
    else:
        gff = ['##gff-version 3\n#AnchoRNA-like file with murasaki anchors\n#no_cds\n']
    with open(fname + '.seqs') as f:
        seqids = []
        for line in f:
            seqids.append(line.strip().split('/')[-1].split('.')[0])
    with open(fname + '.anchors') as f:
        for j, line in enumerate(f):
            flukes = list(zip(*[iter(line.split())]*3))
            assert len(flukes) == len(seqids)
            for i in range(len(flukes)):
                t = 'anchor' if i == 0 else 'fluke'
                name = f'A{j}' if i == 0 else f'A{j}_{seqids[i]}'
                fluke = flukes[i]
                start, stop, strand = int(fluke[0]), int(fluke[1]), fluke[2]
                score = 5*(stop - start + 1)
                gff.append(f'{seqids[i]}\tmurasaki\t{t}\t{start}\t{stop}\t{score}\t{strand}\t.\tName={name}\n')
    with open(fname + '.gff', 'w') as f:
        f.write(''.join(gff))


def convert_meme_motifs(fname, protein=False):
    if protein:
        ref = read_anchors('comparison/anchors50.gff||8')
        offsets = {fluke.seqid: fluke.offset for fluke in ref[0]}
    fts = read_fts(fname + '.txt')
    fts.sort(('motif', 'seqid'))
    for i, (motif, group) in enumerate(fts.groupby('motif').items()):
        for j, ft in enumerate(group):
            ft.name = f'A{i:02d}' if j == 0 else f'A{i:02d}_{ft.seqid}'
            ft.type = 'anchor' if j == 0 else 'fluke'
            ft.meta.setdefault('_gff', {}).word = 3 * motif  # Dummy word of correct length
            if protein:
                ft.meta.setdefault('_gff', {}).offset = offsets[ft.seqid]
    anchors = fts2anchors(fts, no_cds=not protein)
    anchors.write(fname + '.gff')


def remove_anchors_contradicting_alignment(anchors, ali):
    """
    Remove anchors that are not aligned
    """
    new_anchors = []
    for i, anchor in enumerate(anchors):
        slices = set(
            seq.slindex(gap='-.')[anchor.sid[seq.id].start:anchor.sid[seq.id].stop]
            for seq in ali)
        starts = set(s.start for s in slices)
        stops = set(s.stop for s in slices)
        locs = set(
            seq.slindex(gap='-.')[anchor.sid[seq.id].start:anchor.sid[seq.id].stop].stop
            for seq in ali)
        num_gaps = sum(ali[:, min(starts):max(stops)].str.count('-'))
        if (len(stops) == 1 or len(starts) == 1) and num_gaps <= 20:
            new_anchors.append(anchor)
        else:
            print(f'       Remove anchor {i:02d} with starts locations {starts}, stop locations {locs}, max distance {max(stops) - min(stops)}, gaps {num_gaps}')
    anchors.data = new_anchors


def anchor_qc(anchors, ali):
    wlens = [anchor[0].len for anchor in anchors]
    print(f'   min length {min(wlens)}, max length {max(wlens)}, median length {median(wlens)}')
    last_loc = None
    dists = []
    for anchor in anchors:
        locs = set(
            seq.slindex(gap='-.')[anchor.sid[seq.id].start:anchor.sid[seq.id].stop]
            for seq in ali)
        loc = locs.pop()
        if last_loc is None:
            dists.append(loc.start)
        else:
            dists.append(loc.start - last_loc.stop)
        last_loc = loc
    dists.append(len(ali[0]) - loc.stop)
    print(f'   min distance {min(dists)}, max distance {max(dists)}, median distance {median(dists)}')


def overlaps(anchor1, anchor2):
    fluke1 = anchor1[0]
    fluke2 = anchor2.sid[fluke1.seqid]
    return not (fluke1.stop < fluke2.start or fluke2.stop < fluke1.start)


def analyze_anchors():
    names = ['AnchoRNA', 'MS4', 'Murasaki', 'MEME', 'MEME_aa']
    fnames = ['comparison/anchors50.gff', 'comparison_anchors/ms4/pesti_ms4_anchors.gff',
              'comparison_anchors/murasaki/test.gff', 'comparison_anchors/meme/meme.gff',
              'comparison_anchors/meme_aa/meme.gff']
    ali_fname = 'comparison/pesti_hand_curated.stk'

    ali = read(ali_fname)

    # The sequence OM030319 is altered in the hand-curated alignment.
    # Its 5' UTR was removed. But anchors were calculated on the original sequence.
    # We remove it from the alignment.
    ali = ali.select(id_ne='OM030319')
    assert len(ali) == 49
    good_anchors = {}
    for name, fname in zip(names, fnames):
        anchors = read_anchors(fname).sort()
        print(f'Analyzing file {fname}')
        print(f'   {len(anchors)} anchors loaded')
        if not anchors.no_cds:
            anchors._convert_nt()
        anchors.merge_overlapping_anchors()
        print(f'   {len(anchors)} anchors after merging overlapping anchors')
        remove_anchors_contradicting_alignment(anchors, ali)
        print(f'   {len(anchors)} anchors after removing anchors that are not aligned')
        anchor_qc(anchors, ali)
        anchors.write(f'comparison_anchors/anchors_{name}.gff')
        good_anchors[name] = anchors


def plot_overlaps():
    # Check overlap of anchors
    print('Check overlap of anchors')
    names = ['AnchoRNA', 'MS4', 'Murasaki', 'MEME', 'MEME_aa']
    all_anchors = {name: read_anchors(f'comparison_anchors/anchors_{name}.gff') for name in names}
    overlapping_anchors = {}
    for name, anchors in list(all_anchors.items()):
        ref = all_anchors['AnchoRNA']
        not_found_by_anchorna = 0
        for anchor in anchors:
            for ref_anchor in ref:
                if overlaps(anchor, ref_anchor):
                    break
            else:
                not_found_by_anchorna += 1
                overlapping_anchors.setdefault(name, set()).add(f'MEME_aa_{not_found_by_anchorna}')
                #print(f'Anchor {anchor[0]} from {name} does not overlap with any anchor from AnchoRNA')
                # check if this anchor overlaps with MEME_aa
                for ref_anchor2 in all_anchors['MEME_aa']:
                    if overlaps(anchor, ref_anchor2):
                        break
                else:
                    print('Anchor not overlapping neither with MEME_aa nor with AnchoRNA!')
        unique = 0
        for i, ref_anchor in enumerate(ref):
            for anchor in anchors:
                if overlaps(anchor, ref_anchor):
                    overlapping_anchors.setdefault(name, set()).add(str(i))
                    break
            else:
                unique += 1
        if not_found_by_anchorna > 0:
            print(f'   {not_found_by_anchorna} anchors from {name} do not overlap with any anchor from AnchoRNA')
            for anchor in anchors:
                for ref_anchor in ref:
                        if overlaps(anchor, ref_anchor):
                            break

        print(f'   {unique} anchors from AnchoRNA do not overlap with any anchor from {name}')
    overlapping_anchors_venn = overlapping_anchors.copy()
    del overlapping_anchors_venn['MS4']
    del overlapping_anchors_venn['MEME']
    import matplotlib.pyplot as plt
    from matplotlib_venn import venn3
    fig, ax = plt.subplots(figsize=(3, 3))
    venn3(tuple(overlapping_anchors_venn.values()), tuple(overlapping_anchors_venn.keys()), ax=ax)
    plt.savefig('figs/venn_plot.pdf', dpi=300, bbox_inches='tight')
    import upsetplot
    data = upsetplot.from_contents(overlapping_anchors)
    upset = upsetplot.UpSet(data, subset_size="count", facecolor='C0', show_counts='{}')
    axes = upset.plot()
    ax = axes['intersections']
    box = ax.get_position()
    ax.set_position([box.x0, box.y0, box.width, box.height * 0.5])
    ax.spines['left'].set_visible(False)
    ax.yaxis.set_ticks([])
    ax.grid(False)
    axes['totals'].grid(False)
    axes['totals'].set_axis_off()
    plt.savefig('figs/upset_plot.pdf', dpi=300, bbox_inches='tight', pad_inches=0.1)


def barcode_plots():
    import matplotlib.pyplot as plt
    from s05_plots import genome_anchors_plot
    names = ['AnchoRNA', 'MS4', 'Murasaki', 'MEME', 'MEME_aa']
    fig, axes = plt.subplots(len(names), figsize=(5, 1), gridspec_kw={'hspace': 0.1})
    for ax, name in zip(axes, names):
        genome_anchors_plot(anchor_fname=f'comparison_anchors/anchors_{name}.gff', output_fname=None, ax=ax, rasterized=True, color=True if name == 'AnchoRNA' else False)
        ax.annotate(name, (0.05, 0.5), xycoords='axes fraction', size='small', ha='right', va='center')
    fig.savefig('figs/anchor_barcodes.pdf', dpi=300, bbox_inches='tight', transparent=True)
    fig.savefig('figs/anchor_barcodes.svg', dpi=300, bbox_inches='tight', transparent=True)


convert_ms4_anchors('comparison_anchors/ms4/pesti.e.n2-60.k1.0.s50.wdw')
convert_murasaki_anchors('comparison_anchors/murasaki/test')
convert_meme_motifs('comparison_anchors/meme/meme')
convert_meme_motifs('comparison_anchors/meme_aa/meme', protein=True)
analyze_anchors()
barcode_plots()
plot_overlaps()




