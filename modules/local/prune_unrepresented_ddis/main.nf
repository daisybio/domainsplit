// Deletes every DDI with a family that has no domain instance. With
// `--drop_homomer_ddi` it also deletes represented homomer DDIs (same family on
// both sides); the `reason` column of pruned_ddis.tsv tells the two apart.
process PRUNE_UNREPRESENTED_DDIS {
    tag "prune_unrepresented_ddis"
    label 'process_low'
    conda "${moduleDir}/environment.yml"
    container "docker.io/konstantinpelz/domainsplit-general:2.0.0"

    input:
    path domainsplit_db_in, stageAs: 'input.domainsplit.sqlite3'

    output:
    path "domainsplit.sqlite3", emit: domainsplit_db
    path "pruned_ddis.tsv",     emit: pruned
    path "versions.yml",        emit: versions

    script:
    def drop_homomer = params.drop_homomer_ddi.toString().toBoolean() ? '--drop-homomer' : ''
    """
    # NOT cp: on this cluster's NFS, coreutils uses copy_file_range(), which the
    # server satisfies as a server-side copy -- 567 MB "copied" in 0.8 s and then
    # the syscall never returns (BUILD_EXTERNAL_TEST hung 3 h with every byte
    # already on the server; --reflink=never does not opt out, coreutils still
    # takes that path). dd is a plain read()/write() loop, so the bytes actually
    # cross the wire and the call terminates.
    dd if="${domainsplit_db_in}" of=domainsplit.sqlite3 bs=4M status=none

    prune_unrepresented_ddis.py \\
        --db domainsplit.sqlite3 ${drop_homomer} \\
        --report-out pruned_ddis.tsv \\
        --versions versions.yml \\
        --process-name "${task.process}"
    """
}
