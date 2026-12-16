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

#include <set>
#include <map>
#include "dbs.h"
#include "log.h"
#include "missing_cpp_features.h"
#include <algorithm>
#include "taskflow/taskflow.hpp"
#include <taskflow/algorithm/sort.hpp>
// add reading from s3 bucket
#include <aws/core/Aws.h>
#include <aws/s3/S3Client.h>
#include <aws/s3/model/GetObjectRequest.h>
#include <aws/s3/model/Error.h>
#include <iostream>

struct DBSS
{
    typedef int tax_id_t;

    struct DBSAnnot
    {
        tax_id_t tax_id;
        size_t count, offset;

        DBSAnnot(int tax_id, size_t count, size_t offset) : tax_id(tax_id), count(count), offset(offset){}

        bool operator < (const DBSAnnot &x) const
        {
            return tax_id < x.tax_id;
        }

        static std::string annotation_filename(const std::string &dbss) { return dbss + ".annotation"; }
    };

    typedef std::vector<DBSAnnot> DBSAnnotation;
    typedef std::vector<tax_id_t> TaxList;

    struct DBSSReader
    {
        DBSIO::DBSHeader header;
        const std::string dbss;

        DBSSReader(const std::string &dbss) : dbss(dbss){}
        virtual void check_consistency(size_t sum_offset) = 0;
        virtual void load_kmers(std::vector<hash_t> &hashes, tax_id_t tax_id, const DBSAnnot &annot) = 0;
    };
    
    struct DBSSAwsFileReader : public DBSSReader
    {
        const Aws::S3::S3Client& s3_client;
        Aws::S3::Model::HeadObjectRequest head_request;
        Aws::S3::Model::GetObjectRequest file_request;
        std::string bucket_name;
        std::string file_path_key;
        const std::string filename;
        inline static size_t dbss_file_size;
        
        void _bucket_error (const Aws::S3::S3Error& error)
        {
            std::string err_str = std::string("Error code ") + std::to_string(static_cast<int>(error.GetResponseCode()));
            err_str = err_str + std::string(", Error name ") +  error.GetExceptionName();
            err_str = err_str + std::string(", Error message ") + error.GetMessage();
            throw std::runtime_error(err_str);
        }

        //: DBSSReader(filename)
        DBSSAwsFileReader(const std::string &filename, const Aws::S3::S3Client& client)
        : DBSSReader(filename),  s3_client(client)
        {
            // name looks like s3://our_bucket/some/path/...
            size_t bucket_end = filename.find('/',5);
            bucket_name = filename.substr(5, (bucket_end - 5));
            file_path_key = filename.substr((bucket_end + 1));
            
            if (file_path_key == "tree_filter.dbss")
            {
                head_request.SetBucket(bucket_name);
                head_request.SetKey(file_path_key);
                auto outcome = s3_client.HeadObject(head_request);
                if (!outcome.IsSuccess()) { // file exists in bucket
                    _bucket_error(outcome.GetError());
                }
                else
                    DBSS::DBSSAwsFileReader::dbss_file_size = outcome.GetResult().GetContentLength();
            }
            
            file_request.SetBucket(bucket_name);
            file_request.SetKey(file_path_key);
            if (file_path_key == "tree_filter.dbss")
            {
                Aws::String rangeHeader = "bytes=" + std::to_string(0) + "-";
                rangeHeader += std::to_string(sizeof(DBSIO::DBSHeader));
                file_request.SetRange(rangeHeader);
            }
            auto outcome = s3_client.GetObject(file_request);
            if (!outcome.IsSuccess()) {
                _bucket_error(outcome.GetError());
            }
            else {
                // here if it is dbss then write the header
                if (file_path_key == "tree_filter.dbss")
                    outcome.GetResult().GetBody().read((char*)&(DBSSReader::header), sizeof(DBSIO::DBSHeader));
            }
        }
        

        
        virtual void check_consistency(size_t sum_offset) override
        {
            if (sum_offset != DBSS::DBSSAwsFileReader::dbss_file_size)
                throw std::runtime_error("inconsistent dbss annotation file");
        }
        
        
        virtual void load_kmers(std::vector<hash_t> &hashes, tax_id_t tax_id, const DBSAnnot &annot) override
        {
            hashes.clear();
            hashes.resize(annot.count);
            const size_t _BATCH_MAX_BYTES_ =  14680064; // 14 MB, 1835008 kmers
            size_t block_size = (annot.count * sizeof(hash_t));
            size_t batch_offset = annot.offset;
            size_t batch_end = batch_offset + block_size;
            size_t batch_size = (block_size > _BATCH_MAX_BYTES_ ? _BATCH_MAX_BYTES_ : block_size);
            size_t batch_kmer_count = 0;
            int size_left = block_size;
            int v_element_insert = 0;
            while (batch_size && size_left)
            {
                Aws::String rangeHeader = "bytes=" + std::to_string(batch_offset) + "-";
                batch_end = batch_offset + batch_size;
                rangeHeader += std::to_string(batch_end);
                file_request.SetRange(rangeHeader);
                auto outcome = s3_client.GetObject(file_request);
                if (!outcome.IsSuccess()) {
                    _bucket_error(outcome.GetError());
                }
                else {
                    batch_kmer_count = batch_size / sizeof(hash_t);
                    outcome.GetResult().GetBody().read((char*)&hashes[v_element_insert], sizeof(hash_t) * batch_kmer_count);
                    v_element_insert += batch_kmer_count;
                }
                batch_offset += batch_size;
                size_left = (size_left > _BATCH_MAX_BYTES_ ? size_left - _BATCH_MAX_BYTES_:  0);
                batch_size = (size_left <= _BATCH_MAX_BYTES_ ? size_left  : _BATCH_MAX_BYTES_);
            }
        }
    };

    struct DBSSFileReader : public DBSSReader
    {
        std::ifstream f;

        DBSSFileReader(const std::string &dbss) : DBSSReader(dbss), f(dbss, std::ios::binary | std::ios::in)
        {
            if (f.fail() || f.eof())
                throw std::runtime_error(std::string("cannot open dbss ") + dbss);

            IO::read(f, header);
        }

        virtual void check_consistency(size_t sum_offset) override
        {
            if (sum_offset != IO::filesize(dbss))
                throw std::runtime_error("inconsistent dbss annotation file");
        }

        virtual void load_kmers(std::vector<hash_t> &hashes, tax_id_t tax_id, const DBSAnnot &annot) override
        {
            hashes.clear();
            IO::load_vector_no_size(f, hashes, annot.offset, annot.count);
        }
    };

    struct DBSSFolderReader : public DBSSReader
    {
        DBSSFolderReader(const std::string &dbss) : DBSSReader(dbss)
        {
            std::ifstream f(dbss + "/" + "header");
            if (f.fail() || f.eof())
                throw std::runtime_error(std::string("cannot open dbss header ") + dbss);

            f >> header.kmer_len;
        }

        virtual void check_consistency(size_t sum_offset) override {}; // doing nothing at the moment

        virtual void load_kmers(std::vector<hash_t> &hashes, tax_id_t tax_id, const DBSAnnot &annot) override 
        {
            auto filename = tax_id_to_filename(dbss, tax_id);
		    auto kmer_len = DBSIO::load_dbs(filename, hashes);
            if (kmer_len != header.kmer_len)
                throw std::runtime_error(filename + std::string("kmer_len of ") + std::to_string(kmer_len) + " is inconsistent with the header kmer_len of " + std::to_string(header.kmer_len));

            if (annot.count != hashes.size())
                throw std::runtime_error(filename + std::string("kmer number of ") + std::to_string(hashes.size()) + " is inconsistent with the annotation kmer number of " + std::to_string(annot.count));
        };

        static std::string tax_id_to_filename(const std::string &dbss, int tax_id)
        {
            return dbss + "/" + std::to_string(tax_id) + ".db";
        }
    };

    static std::unique_ptr<DBSSReader> make_reader(const std::string &dbss)
    {
        if (IO::file_exists(dbss))
            return make_unique<DBSSFileReader>(dbss);

        if (IO::is_folder(dbss + ".split"))
            return make_unique<DBSSFolderReader>(dbss + ".split");

        throw std::runtime_error(std::string("cannot open dbss ") + dbss);
    }

    static size_t load_dbs_annotation(std::unique_ptr<DBSS::DBSSAwsFileReader> &annot_reader, DBSAnnotation &annotation)
    {
        size_t _load = 0;
        
        auto outcome = annot_reader->s3_client.GetObject(annot_reader->file_request);
        if (!outcome.IsSuccess()) {
            annot_reader->_bucket_error(outcome.GetError());
        }
        _load =  DBSS::load_dbs_annotation(outcome.GetResult().GetBody(), annotation);
        return _load;
    }
    
    //static size_t load_dbs_annotation(const std::string &filename, DBSAnnotation &annotation)
    static size_t load_dbs_annotation(std::istream &f, DBSAnnotation &annotation)
    {
        //std::ifstream f(filename);
        if (f.fail())
            throw std::runtime_error("cannot open dbss annotation file");

        size_t offset = sizeof(DBSIO::DBSHeader) + sizeof(size_t);
        tax_id_t prev_tax = 0;

        while (!f.eof())
        {
            DBSAnnot a(0, 0, 0);
            f >> a.tax_id >> a.count;
            if (f.fail())
                break;

            if (!a.count)
                throw std::runtime_error("bad annotation format - bad count");

            if (prev_tax >= a.tax_id)
                throw std::runtime_error("bad annotation format - tax less");

            a.offset = offset;
            annotation.push_back(a);
            offset += sizeof(hash_t) *a.count;
            prev_tax = a.tax_id;
        }

        return offset;
    }

    static TaxList load_tax_list(std::unique_ptr<DBSS::DBSSAwsFileReader> &tax_list_reader)
    {
        TaxList _taxes;
        auto outcome = tax_list_reader->s3_client.GetObject(tax_list_reader->file_request);
        if (!outcome.IsSuccess()) {
            tax_list_reader->_bucket_error(outcome.GetError());
        }
        _taxes =  DBSS::load_tax_list(outcome.GetResult().GetBody());
        return _taxes;
    }
    
    //static TaxList load_tax_list(const std::string &filename)
    static TaxList load_tax_list(std::istream &f)
    {
        //std::ifstream f(filename);
        if (f.fail())
            throw std::runtime_error("cannot open tax list file");

        TaxList taxes;

        while (!f.eof())
        {
            tax_id_t t = 0;
            f >> t;
            if (f.fail())
                break;

            taxes.push_back(t);
        }

        if (!f.eof())
            throw std::runtime_error("bad tax list file format");

        std::sort(taxes.begin(), taxes.end());
        return taxes;
    }

    template <class C>
    static void load_dbss(std::vector<C> &hash_array, std::unique_ptr<DBSSReader> &dbss_reader, const TaxList &tax_list, const DBSAnnotation &annotation, int num_threads)
    {
        hash_array.clear();

        size_t total_hashes_count = 0;
        for (auto tax_id : tax_list)
            for (auto& annot : annotation)
                if (annot.tax_id == tax_id)
                    total_hashes_count += annot.count;

        hash_array.reserve(total_hashes_count);

        {        
            std::vector<hash_t> hashes;
            for (auto tax_id : tax_list)
                for (auto& annot : annotation) 
                    if (annot.tax_id == tax_id && annot.count > 0) 
                    {
                        dbss_reader->load_kmers(hashes, tax_id, annot);
                        for (auto hash : hashes)
                            hash_array.emplace_back(hash, annot.tax_id);
                    }
        }

        if (hash_array.size() != total_hashes_count)
        {
            std::cerr << hash_array.size() << " of " << total_hashes_count << " loaded " << std::endl;
            throw std::runtime_error("unable to load all kmers");
        }
        
        LOG("dbss parts loaded (" << (total_hashes_count / 1000 / 1000) << "m kmers)");
        if (num_threads > 0) {
            tf::Executor executor(num_threads);
            tf::Taskflow taskflow;
            taskflow.sort(hash_array.begin(), hash_array.end());
            executor.run(taskflow).wait();
        } else {    
            std::sort(hash_array.begin(), hash_array.end()); // todo: parallel sort in new C++
        }
        LOG("dbss parts merged");
    }
};

