// Replicate consensus per <target>_<condition> group (IDR for narrow, overlap for broad),
// and per-sample replicable peaks (found in >= consensus_min_reps replicates) for DiffBind.

include { IDR_CONSENSUS; BROAD_CONSENSUS; REPLICABLE_PEAKS } from '../../modules/local/consensus'

workflow CONSENSUS_PEAKS {
    take:
    peaks     // [meta, peaks]
    relaxed   // [meta, relaxed peaks]
    groups    // consensusGroups(): key -> [key, target, condition, target_type, peak_type, samples]

    main:
    // sample id -> consensus group keys it belongs to
    def groupsOf = [:]
    groups.each { k, g -> g.samples.each { id -> groupsOf[id] = (groupsOf[id] ?: []) + [k] } }

    ch_grouped = peaks
        .map { m, p -> [m.id, m, p] }
        .join(relaxed.map { m, r -> [m.id, r] })
        .flatMap { id, m, p, r ->
            (groupsOf[id] ?: []).collect { k -> [groupKey(k, groups[k].samples.size()), [m.replicate.toString(), p, r]] }
        }
        .groupTuple()
        .map { k, items ->
            def s = items.sort { a, b -> a[0] <=> b[0] }   // stable order -> stable task hashes for -resume
            def key = k.toString()
            [key, groups[key], s.collect { it2 -> it2[1] }, s.collect { it2 -> it2[2] }]
        }
        .branch { _key, info, _filtered, _rlx ->
            narrow: info.peak_type == 'narrow'
            broad: true
        }
    IDR_CONSENSUS(ch_grouped.narrow.map { key, info, filtered, rlx -> [key, info, rlx, filtered] })
    BROAD_CONSENSUS(ch_grouped.broad.map { key, info, filtered, _rlx -> [key, info, filtered] })

    REPLICABLE_PEAKS(
        peaks
            .flatMap { m, pk ->
                (groupsOf[m.id] ?: []).findAll { k -> groups[k].condition != 'all' }
                    .collect { k -> [groupKey(k, groups[k].samples.size()), [m.id, pk]] }
            }
            .groupTuple()
            .map { k, items ->
                def s = items.sort { a, b -> a[0] <=> b[0] }
                [k.toString(), s.collect { r -> r[0] }, s.collect { r -> r[1] }]
            }
    )

    emit:
    consensus = IDR_CONSENSUS.out.consensus.mix(BROAD_CONSENSUS.out.consensus)   // [key, info, consensus peaks]
}
