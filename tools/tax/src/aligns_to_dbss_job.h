/*===========================================================================
*
*                            PUBLIC DOMAIN NOTICE
*               National Center for Biotechnology Information
*
*  This software/database is a "United States Government Work" under the
*  terms of the United States Copyright Act.  It was written as part of
*  the author's official duties as a United States Government employee and
*  thus cannot be copyrighted.  This software/database is freely available
*  to the public for use. The National Library of Medicine and the U.S.
*  Government have not placed any restriction on its use or reproduction.
*
*  Although all reasonable efforts have been taken to ensure the accuracy
*  and reliability of the software and data, the NLM and the U.S.
*  Government do not and cannot warrant the performance or results that
*  may be obtained by using this software or data. The NLM and the U.S.
*  Government disclaim all warranties, express or implied, including
*  warranties of performance, merchantability or fitness for any particular
*  purpose.
*
*  Please cite the author in any work or product based on this material.
*
* ===========================================================================
*
*/

#pragma once

#include "aligns_to_dbs_job.h"
#include "dbss.h"
#include <aws/core/Aws.h>

struct DBSSJob : public DBSJob
{
    const std::string bucket_prefix = "s3://";
//    Aws::SDKOptions options;
    
    DBSSJob(const std::string &dbss, const std::string &dbss_tax_list, int num_threads)
    {
        if (dbss.compare(0,5,bucket_prefix) == 0)
        {
            // do aws
//            Aws::SDKOptions options;
//            Aws::InitAPI(options);
            
            {
                std::unique_ptr<DBSS::DBSSReader> dbss_reader (new DBSS::DBSSAwsFileReader(dbss));
                kmer_len = dbss_reader->DBSSReader::header.kmer_len;
                
                // it will assume it is the same bucket as the db !!!!
                const std::string annot_file = DBSS::DBSAnnot::annotation_filename(dbss);
                auto annot_reader = make_unique<DBSS::DBSSAwsFileReader>(annot_file);
                DBSS::DBSAnnotation annotation;
                auto sum_offset = DBSS::load_dbs_annotation(annot_reader, annotation);
                annot_reader->check_consistency(sum_offset);
                std::ifstream tax_list_stream(dbss_tax_list);
                auto tax_list = DBSS::load_tax_list(tax_list_stream);
                // this exists and works but for testing used it locally
                //auto tax_list_reader = make_unique<DBSS::DBSSAwsFileReader>(dbss_tax_list);
                //auto tax_list = DBSS::load_tax_list(tax_list_reader);
                DBSS::load_dbss(hash_array, dbss_reader, tax_list, annotation, num_threads);
                dbss_reader.release();
                annot_reader.release();
            }
            // done aws
            //Aws::ShutdownAPI(options);
        }
        else
        {
            auto dbss_reader = DBSS::make_reader(dbss);
            kmer_len = dbss_reader->header.kmer_len;
            
            std::ifstream annot_file(DBSS::DBSAnnot::annotation_filename(dbss));
            DBSS::DBSAnnotation annotation;
            auto sum_offset = DBSS::load_dbs_annotation(annot_file, annotation);
            //auto sum_offset = DBSS::load_dbs_annotation(DBSS::DBSAnnot::annotation_filename(dbss), annotation);
            dbss_reader->check_consistency(sum_offset);
            
            //auto tax_list = DBSS::load_tax_list(dbss_tax_list);
            std::ifstream tax_list_stream(dbss_tax_list);
            auto tax_list = DBSS::load_tax_list(tax_list_stream);
            DBSS::load_dbss(hash_array, dbss_reader, tax_list, annotation, num_threads);
        }
    }
    
};
