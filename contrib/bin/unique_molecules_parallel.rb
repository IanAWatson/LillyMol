#!/usr/bin/env ruby

require_relative "lib/iwcmdline_v2.rb"
require_relative "lib/parallel_support.rb"
require "tmpdir"
require "fileutils"
require "shellwords"

$expert = false

def usage(rc)
  $stderr << "Multi-threaded version of unique_molecules, can also do common_names via the -exe option\n"
  $stderr << "unique_molecules_parallel -thr 16 -S out ... file1\n"
  $stderr << "Note that only one input file can be processed\n";
  $stderr << "Uses msort_parallel to first sort the file into disparate chunks\n";
  $stderr << " -S <stem>          output stem - mandatory\n"
  $stderr << " -thr <nthreads>    number of threads to use\n"
  $stderr << " -nj                do NOT join the output files, leave in split form\n"
  $stderr << " -exe <exe>         unique_molecules executable to use (default unique_molecules.sh)\n" if $expert
  $stderr << "                    use '-exe common_names.sh' to do common names\n" if $expert
  $stderr << " -msort ... -msort  additional options passed to msort_parallel\n" if $expert
  $stderr << " -tmpdir <dir>      directory for temporary files\n" if ($expert)
  $stderr << " -log <stem>        redirect stderr to individual log files - which are removed\n"
  $stderr << "                    you probably want this to avoid screens full of warning messages\n"
  $stderr << " -keeplog           do NOT remove the logfiles\n"
  $stderr << " -v                 verbose output\n"
  $stderr << "All other options are passed directly to unique_molecules\n"

  exit(rc)
end

def unique_molecules_parallel

  cl = IWCmdlineV2.new("-v-thr=ipos-tmpdir=s-S=s-exe=xfile-nj-log=s-keeplog-msort=close")

  verbose = cl.option_present('v')

  unique_molecules = if cl.option_present('exe') 
            cl.value('exe')
          else
            'unique_molecules.sh'
          end

  if ARGV.empty?
    $stderr << "Insufficient arguments\n"
    usage(2)
  end

  unless cl.option_present('S')
    $stderr << "Must specify output file name via the -S option\n"
    usage(1)
  end

  nthreads = if cl.option_present('thr')
               cl.value('thr')
             else
               2
             end

  # We prefer /node/scratch to /tmp as it is usually larger
  tmpdir = '/tmp'
  if FileTest.directory?('/node/scratch')
    tmpdir = '/node/scratch'
  end

  if cl.option_present('tmpdir')
    tmpdir = cl.value('tmpdir')

    Dir.mkdir(tmpdir) unless (FileTest.directory?(tmpdir))
  end

  # -p is an input resource, not an additional positional molecule file.
  positional_check = []
  skip_previous = false
  ARGV.each do |arg|
    if skip_previous
      skip_previous = false
      next
    end
    if arg == '-p'
      skip_previous = true
      next
    end
    positional_check << arg
  end
  PSupport::looks_like_multiple_files(positional_check) && exit(1)

  input_file = ARGV.pop

  sfile = cl.value('S')

  rejoin = if cl.option_present('nj')
             false
           else
             true
           end

  workdir = Dir.mktmpdir("unique_molecules_", tmpdir)
  at_exit { FileUtils.remove_entry(workdir) if File.directory?(workdir) }
  stem = File.join(workdir, "unique")
  dstem = File.join(workdir, "sorted")

  # First task is to sort the file
  msort_options = if cl.option_present('msort')
                   cl.value('msort')
                 else
                   ""
                 end
  cmd = ["msort_parallel", *Shellwords.split(msort_options), "-h", nthreads.to_s,
         "-p", "-D", dstem, "-M", "nc=#{nthreads}", "-k", "formula", input_file]
  $stderr << "Executing #{cmd.shelljoin}\n" if verbose
  exit 1 unless system(*cmd)

  dfiles = []
  (0...nthreads).each do |i|
    fname = "#{dstem}#{i}.smi"
    unless File.file?(fname)
      $stderr << "msort did not create #{fname}\n"
      exit 1;
    end

    dfiles << fname
  end

  common_args = ARGV.dup

  log_stem = if cl.option_present('log')
              cl.value('log')
            else
              false
            end

  keeplog = cl.option_present('keeplog')

  smiles_files = (0...nthreads).to_a.map { |i| "#{stem}#{i}" }
  log_files = if log_stem
                (0...nthreads).to_a.map { |i| "#{log_stem}#{i}.log" }
              else
                []
              end

  pids = Array.new

  (0...nthreads).each do |i|
    if File.zero?(dfiles[i])
      File.write("#{smiles_files[i]}.smi", "")
      next
    end
    cmd = [unique_molecules, *common_args, "-S", smiles_files[i], dfiles[i]]
    cmd << "-v" if keeplog
    $stderr << "Executing #{cmd.shelljoin}\n" if verbose
    p = fork {
      if log_stem
        $stderr.reopen(log_files[i], "w")
      end
      exec(*cmd)
    }

    pids.push(p)
  end

  succeeded = true
  pids.each do |p|
    _, status = Process.wait2(p)
    succeeded = false unless status.success?
  end
  exit 1 unless succeeded

  # Append suffixes to chunk files.
  smiles_files = smiles_files.map { |fname| "#{fname}.smi" }

  exit 1 unless PSupport::all_files_exist(smiles_files)

  PSupport::remove_files(log_files) unless keeplog

  unless rejoin
    # Preserve the documented unjoined files outside the temporary directory.
    smiles_files.each_with_index { |path, i| FileUtils.mv(path, File.join(tmpdir, "#{File.basename(sfile)}#{i}.smi")) }
    exit 0
  end

  destination = "#{sfile}.smi"
  tmp = "#{destination}.tmp.#{$$}"
  begin
    File.open(tmp, "wb") do |output|
      smiles_files.each { |path| File.open(path, "rb") { |input| IO.copy_stream(input, output) } }
    end
    File.rename(tmp, destination)
  ensure
    File.unlink(tmp) if File.exist?(tmp)
  end

  PSupport::remove_files(smiles_files)
end

unique_molecules_parallel
