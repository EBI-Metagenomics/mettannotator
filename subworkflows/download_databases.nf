/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DOWNLOAD DATABASES AUX WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { AMRFINDER_PLUS_GETDB                      } from '../modules/local/amrfinder_plus_getdb'
include { ANTISMASH_GETDB                           } from '../modules/local/antismash_getdb'
include { DBCAN_GETDB                               } from '../modules/local/dbcan_getdb'
include { DEFENSE_FINDER_GETDB                      } from '../modules/local/defense_finder_getdb'
include { EGGNOG_MAPPER_GETDB                       } from '../modules/local/eggnog_getdb'
include { INTERPROSCAN_GETDB                        } from '../modules/local/interproscan_getdb'
include { INTERPRO_ENTRY_LIST_GETDB                 } from '../modules/local/interpro_list_getdb'
include { RFAM_GETMODELS                            } from '../modules/local/rfam_getmodels'
include { BAKTA_GETDB                               } from '../modules/local/bakta_getdb'
include { PSEUDOFINDER_GETDB                        } from '../modules/local/pseudofinder_getdb'
include { DIAMOND_GETDB as DIAMOND_GETDB_UNIREF90   } from '../modules/local/diamond_getdb'
include { DIAMOND_GETDB as DIAMOND_GETDB_UNIREF50   } from '../modules/local/diamond_getdb'
include { KOFAM_GETDB                               } from '../modules/local/kofam_getdb'

// Folders from older dev runs only have the unfiltered db.dmnd
def existing_diamond_db(dir) {
    def db = file("${dir}/db.filtered.dmnd")
    if (!db.exists()) {
        error("${db} not found: ${dir} predates the ProtNLM filtering. Delete it so the pipeline rebuilds it.")
    }
    return tuple(db, file("${dir}/VERSION.txt", checkIfExists: true).text)
}


workflow DOWNLOAD_DATABASES {

    main:

        amrfinder_plus_db = channel.empty()
        antismash_db = channel.empty()
        defense_finder_db = channel.empty()
        dbcan_db = channel.empty()
        interproscan_db = channel.empty()
        interpro_entry_list = channel.empty()
        eggnog_db = channel.empty()
        bakta_db = channel.empty()
        pseudofinder_db = channel.empty()
        diamond_uniref90_db = channel.empty()
        diamond_uniref50_db = channel.empty()
        kofam_db = channel.empty()
        amrfinder_plus_dir = file("$params.dbs/amrfinder/")
        antismash_dir = file("$params.dbs/antismash")
        defense_finder_dir = file("$params.dbs/defense_finder/")
        dbcan_dir = file("$params.dbs/dbcan/")
        interproscan_dir = file("$params.dbs/interproscan")
        interpro_entry_list_dir = file("$params.dbs/interpro_entry_list/")
        eggnog_data_dir = file("$params.dbs/eggnog")
        rfam_ncrna_models = file("$params.dbs/rfam_models/rfam_ncrna_cms")
        bakta_dir = file("$params.dbs/bakta")
        pseudofinder_dir = file("$params.dbs/uniprot_sprot")
        diamond_uniref90_dir = file("$params.dbs/uniref90")
        diamond_uniref50_dir = file("$params.dbs/uniref50")
        kofam_dir = file("$params.dbs/kofam")

        if (amrfinder_plus_dir.exists()) {
            amrfinder_plus_db = tuple(
                amrfinder_plus_dir,
                file("${amrfinder_plus_dir}/VERSION.txt", checkIfExists: true).text // the DB version
            )
            log.info("AMRFinder plus database exists, or at least the expected folder.")
        } else {
            AMRFINDER_PLUS_GETDB()
            amrfinder_plus_db = AMRFINDER_PLUS_GETDB.out.amrfinder_plus_db.first()
        }

        if (antismash_dir.exists()) {
            antismash_db = tuple(
                antismash_dir,
                file("${antismash_dir}/VERSION.txt", checkIfExists: true).text // the DB version
            )
            log.info("AntiSMASH database exists, or at least the expected folder.")
        } else {
            ANTISMASH_GETDB()
            antismash_db = ANTISMASH_GETDB.out.antismash_db.first()
        }


        if (defense_finder_dir.exists()) {
            log.info("Defense Finder models exists, or at least the expected folder.")
            defense_finder_db = tuple(
                defense_finder_dir,
                file("${defense_finder_dir}/VERSION.txt", checkIfExists: true).text // the DB version
            )
        } else {
            DEFENSE_FINDER_GETDB()
            defense_finder_db = DEFENSE_FINDER_GETDB.out.defense_finder_db.first()
        }

        if (dbcan_dir.exists()) {
            log.info("DBCan database exists, or at least the expected folder.")
            dbcan_db = tuple(
                dbcan_dir,
                file("${dbcan_dir}/VERSION.txt", checkIfExists: true).text // the DB version
            )
        } else {
            DBCAN_GETDB()
            dbcan_db = DBCAN_GETDB.out.dbcan_db.first()
        }

        if (interproscan_dir.exists()) {
            log.info("InterproScan database exists, or at least the expected folder.")
            interproscan_db = tuple(
                interproscan_dir,
                file("${interproscan_dir}/VERSION.txt", checkIfExists: true).text // the DB version
            )
        } else {
            INTERPROSCAN_GETDB()
            interproscan_db = INTERPROSCAN_GETDB.out.interproscan_db.first()
        }

        if (interpro_entry_list_dir.exists()) {
            log.info("InterPro entry list file exists, or at least the expected folder.")
            interpro_entry_list = tuple(
                interpro_entry_list_dir,
                file("${interpro_entry_list_dir}/VERSION.txt", checkIfExists: true).text // the DB version
            )
        } else {
            INTERPRO_ENTRY_LIST_GETDB()
            interpro_entry_list = INTERPRO_ENTRY_LIST_GETDB.out.interpro_entry_list.first()
        }

        if (eggnog_data_dir.exists()) {
            log.info("EggNOG mapper database exists, or at least the expected folder.")
            eggnog_db = tuple(
                eggnog_data_dir,
                file("${eggnog_data_dir}/VERSION.txt", checkIfExists: true).text
            )
        } else {
            EGGNOG_MAPPER_GETDB()
            eggnog_db = EGGNOG_MAPPER_GETDB.out.eggnog_db.first()
        }

        if (!rfam_ncrna_models.exists()) {
            RFAM_GETMODELS()
            rfam_ncrna_models = RFAM_GETMODELS.out.rfam_ncrna_cms.first()
        } else {
            log.info("RFam model files exists, or at least the expected folders.")
            rfam_ncrna_models = tuple(
                rfam_ncrna_models,
                file("${rfam_ncrna_models}/VERSION.txt", checkIfExists: true).text
            )
        }

        if (pseudofinder_dir.exists()) {
            log.info("Pseudofinder database exists, or at least the expected folder.")
            pseudofinder_db = tuple(
                pseudofinder_dir,
                file("${pseudofinder_dir}/VERSION.txt", checkIfExists: true).text // the DB version
            )
        } else {
            PSEUDOFINDER_GETDB()
            pseudofinder_db = PSEUDOFINDER_GETDB.out.pseudofinder_db.first()
        }

        if (diamond_uniref90_dir.exists()) {
            log.info("DIAMOND UniRef90 database exists, or at least the expected folder.")
            diamond_uniref90_db = existing_diamond_db(diamond_uniref90_dir)
        } else {
            DIAMOND_GETDB_UNIREF90("uniref90", params.diamond_uniref90_db_version)
            diamond_uniref90_db = DIAMOND_GETDB_UNIREF90.out.diamond_uniref_db.first()
        }

        if (diamond_uniref50_dir.exists()) {
            log.info("DIAMOND UniRef50 database exists, or at least the expected folder.")
            diamond_uniref50_db = existing_diamond_db(diamond_uniref50_dir)
        } else {
            DIAMOND_GETDB_UNIREF50("uniref50", params.diamond_uniref50_db_version)
            diamond_uniref50_db = DIAMOND_GETDB_UNIREF50.out.diamond_uniref_db.first()
        }

        if (kofam_dir.exists()) {
            log.info("KOfam database exists, or at least the expected folder.")
            def kofam_version = file("${kofam_dir}/VERSION.txt", checkIfExists: true).text.trim()
            if (kofam_version != params.kofam_hmm_database_version) {
                log.warn("${kofam_dir} holds KOfam ${kofam_version}, not the requested ${params.kofam_hmm_database_version}. Using ${kofam_version}; delete the folder to download ${params.kofam_hmm_database_version}.")
            }
            kofam_db = tuple(
                file("${kofam_dir}/kofam_modified.hmm", checkIfExists: true),
                file("${kofam_dir}/ko_list", checkIfExists: true),
                kofam_version
            )
        } else {
            def kofam_archive = "https://www.genome.jp/ftp/db/kofam/archives/${params.kofam_hmm_database_version}"
            KOFAM_GETDB(
                file("${kofam_archive}/profiles.tar.gz"),
                file("${kofam_archive}/ko_list.gz"),
                params.kofam_hmm_database_version
            )
            kofam_db = KOFAM_GETDB.out.kofam_db.first()
        }

        if (params.bakta) {
            if (bakta_dir.exists()) {
                log.info("Bakta database exists, or at least the expected folders.")
                bakta_db = tuple(
                    bakta_dir,
                    file("${bakta_dir}/VERSION.txt", checkIfExists: true).text
                )
            } else {
                BAKTA_GETDB()
                bakta_db = BAKTA_GETDB.out.bakta_db.first()
            }
        }
    emit:
        amrfinder_plus_db = amrfinder_plus_db
        antismash_db = antismash_db
        defense_finder_db = defense_finder_db
        dbcan_db = dbcan_db
        interproscan_db = interproscan_db
        interpro_entry_list = interpro_entry_list
        eggnog_db = eggnog_db
        rfam_ncrna_models = rfam_ncrna_models
        bakta_db = bakta_db
        pseudofinder_db = pseudofinder_db
        diamond_uniref90_db = diamond_uniref90_db
        diamond_uniref50_db = diamond_uniref50_db
        kofam_db = kofam_db
}
