#!/usr/bin/env perl
# run_all_checks.pl [group ...]      (no argument = all groups)
# Groups: baseline composite breakcomp singlerow dna rna altloc inscode
#         hetstd intra regions peptides large selfcons negative
# Options: --root DIR --tools DIR --py PYTHON --jobs N --jobs-large N --list
use strict;
use warnings;
use Getopt::Long qw(GetOptions);
use File::Path qw(make_path remove_tree);
use Time::HiRes qw(time);
use IO::Compress::Gzip qw(gzip $GzipError);

my %o = (root => '/tmp/rc', tools => 'tools', py => 'python3',
         jobs => 4, 'jobs-large' => 2);
my ($worker, $list) = (0, 0);
GetOptions(\%o, 'root=s', 'tools=s', 'py=s', 'jobs=i', 'jobs-large=i',
           'worker' => \$worker, 'list' => \$list) or die "bad options\n";
my ($ROOT, $TOOLS, $PY) = @o{qw(root tools py)};

# ---------------------------------------------------------------- helpers
# run_cmd(\@cmd, $outfile, $stdin_file): no shell, output to file; returns exit code
sub run_cmd {
    my ($cmd, $out, $in) = @_;
    my $pid = fork() // die "fork: $!";
    if (!$pid) {
        $ENV{PYTHONHASHSEED} = 0;
        open STDOUT, '>', $out or die "$out: $!";
        open STDERR, '>&', \*STDOUT;
        if (defined $in) { open STDIN, '<', $in or die "$in: $!"; }
        exec @$cmd or do { print STDERR "exec failed: $!\n"; exit 127 };
    }
    waitpid $pid, 0;
    return $? >> 8;
}

sub slurp {
    my $f = shift;
    open my $h, '<', $f or return '';
    local $/;
    return scalar <$h>;
}

# True if the text looks like a Python crash.
sub crashed {
    my $t = shift;
    return $t =~ m{
        ^                       # start of a line (needs /m)
        (?:                     # either of two alternatives, not captured:
            Traceback           #   "Traceback (most recent call last):"
          |
            \w*Error:\          #   "ModuleNotFoundError: ", "ValueError: " ...
                                #   \w* = any word chars, "\ " = literal space
        )
    }mx;                        # m: ^ matches at every line; x: allow comments
}

# Last non-blank line, cut to 170 characters.
sub lastline {
    my @l = grep { /\S/ } split /\n/, shift;   # \S = at least one non-space char
    return @l ? substr($l[-1], 0, 170) : '';
}

# triage_summary(file) -> (tally string, number of sites with differing ligand props)
sub triage_summary {
    my $t = slurp(shift);

    # Count how often the phrase occurs (list assignment in scalar context).
    my $props = () = $t =~ /ligand\ properties\ differ/gx;

    my @tally;
    # Grab the block between the "== tally" header and the "== first" header.
    if ($t =~ m{
            ==\ tally           # the header text
            [^\n]*\n            # rest of the header line, then its newline
            (.*?)               # CAPTURE 1: block body, non-greedy (shortest match)
            (?: ==\ first       # ... up to the next header
              | \z )            # ... or the end of the string
        }sx) {                  # s: "." also matches newlines
        my $block = $1;
        for my $line (split /\n/, $block) {
            if ($line =~ m{
                    ^\s+                # indentation
                    (\S+)               # 1: interaction type, e.g. hydrogen_bond
                    \s+
                    (.+?)               # 2: class, may contain spaces,
                                        #    e.g. "B_ONLY ligprops-differ"
                    \s+
                    (\d+)               # 3: the count
                    \s*$                # optional trailing blanks, end of line
                }x) {
                push @tally, "$1 $2 $3";
            }
        }
    }
    return (join(';', @tally), $props);
}

# ------------------------------------------------------------ worker jobs
sub job_check {                       # mode name args id
    my ($mode, $name, $args, $id) = @_;
    $args = '' if $args eq '-';
    my $l   = lc $id;
    my $out = "$ROOT/$name";
    make_path($out);
    my $t0  = time();
    my $cf  = "$out/$l.compare.txt";
    my $rc  = run_cmd([$PY, "$TOOLS/compare_routes.py", '-i', $id, '--out', $out,
                       "--plip-args=$args"], $cf);
    my $el  = sprintf '%.0fs', time() - $t0;
    my $txt = slurp($cf);

    if ($mode eq 'refuse') {
        if ($txt =~ /cif\ route\ FAILED/x) {          # compare_routes printed a CIF failure
            my ($msg) = slurp("$out/$l/cif/run.log") =~ m{
                ^(Error\ loading [^\n]*)              # 1: the PLIP error line
            }mx;                                      # m: ^ matches at any line start
            return "$name $id OK (refused, $el): " . substr($msg // '', 0, 160);
        }
        return "$name $id UNEXPECTED: CIF route did not refuse ($el)";
    }
    return "$name $id CRASH (compare_routes, $el): " . lastline($txt) if crashed($txt);

    if ($txt =~ m{
            (                       # CAPTURE 1: the whole message
              \[ .*? \]             #   "[1BE9]"  (escaped brackets, non-greedy)
              \ \w+                 #   " cif" or " pdb"
              \ route\ FAILED       #   " route FAILED"
              [^\n]*                #   the rest of the line
            )
        }x) {
        return "$name $id FAILED ($el): " . substr($1, 0, 190);
    }

    my $tf = "$out/$l.triage.txt";
    run_cmd([$PY, "$TOOLS/triage_routes.py", "$out/$l/pdb", "$out/$l/cif"], $tf);
    my $tt = slurp($tf);
    return "$name $id CRASH (triage_routes, $el): " . lastline($tt) if crashed($tt);

    my ($diff) = $txt =~ m{
        ( ==\ differing\ contacts   # CAPTURE 1: "== differing contacts: CIF only 4, PDB only 1"
          [^\n]* )                  # up to the end of the line
    }x;
    my ($tally, $props) = triage_summary($tf);
    return "$name $id rc=$rc $el | " . ($diff // 'no diff line')
         . " | ligprops-differ-sites=$props | $tally";
}

sub job_selfcons {                    # id
    my ($id) = @_;
    my $l   = lc $id;
    my $cif = "$ROOT/selfcons_fetch/$l/cif/$l.cif";
    return "selfcons $id: no cif ($cif)" unless -f $cif;
    my $o = "$ROOT/selfcons/$l";
    remove_tree($o);
    make_path(map { "$o/$_" } qw(plain norm auth gz stdin));
    my @base = ($PY, '-m', 'plip.plipcmd');
    my @auth = ('--cif-normalize', '--cif-author-ids');
    run_cmd([@base, '-f', $cif, '-x', '-o', "$o/plain"], "$o/plain.log");
    run_cmd([@base, '-f', $cif, '--cif-normalize', '-x', '-o', "$o/norm"], "$o/norm.log");
    run_cmd([@base, '-f', $cif, @auth, '-x', '-o', "$o/auth"], "$o/auth.log");
    gzip($cif => "$o/$l.cif.gz") or return "selfcons $id: gzip failed: $GzipError";
    run_cmd([@base, '-f', "$o/$l.cif.gz", @auth, '-x', '-o', "$o/gz"], "$o/gz.log");
    run_cmd([@base, '-f', '-', @auth, '-x', '-o', "$o/stdin"], "$o/stdin.log", $cif);

    my @res;
    for my $p (['plain','norm'], ['norm','auth'], ['auth','gz'], ['auth','stdin']) {
        my ($a, $b) = @$p;
        my @ra = glob("$o/$a/*_report.xml");     # arrays: glob in boolean context is stateful
        my @rb = glob("$o/$b/*_report.xml");
        if (@ra && @rb) {
            my $f  = "$o/${a}_vs_$b.txt";
            my $rc = run_cmd([$PY, "$TOOLS/triage_routes.py", "$o/$a", "$o/$b"], $f);
            my ($tally) = triage_summary($f);
            my $tag = crashed(slurp($f)) ? 'CRASH' : "exit=$rc";
            push @res, "selfcons $id $a vs $b: $tag $tally";
        } else {
            push @res, "selfcons $id $a vs $b: skipped (see $o/*.log)";
        }
    }
    for my $r (qw(gz stdin)) {          # temp-path leak check
        for my $x (glob "$o/$r/*_report.xml") {
            my ($s) = slurp($x) =~ m{
                <source_file>       # opening tag
                (.*?)               # CAPTURE 1: the text, non-greedy
                </source_file>      # closing tag
            }x;
            push @res, "selfcons $id source_file($r): " . ($s // '?');
        }
    }
    return join "\n", @res;
}

if ($worker) {
    # Positional arguments come after "--", so values like "--intra A" are safe.
    my ($mode, @rest) = @ARGV;
    my $line = $mode eq 'selfcons' ? job_selfcons(@rest) : job_check($mode, @rest);
    print "$line\n";
    exit 0;
}

# ---------------------------------------------------------- group tables
# [ mode, name, args, ids... ]  ("-" = no args); heavy groups go to the second queue
my %GROUPS = (
  baseline  => [[run => 'baseline', '-', qw(1DMJ 1RS7 1I6P 1UGB 2NWO 3T84 3QM4 4IIN 3WJ7 4Q84 7VTD)]],
  composite => [[run => 'composite_nuc',   '-', qw(1MND 3OS3 6GFU 5KU1 4FHW 6QIE 6Z19)],
                [run => 'composite_sugar', '-', qw(1DEO 1SR0 3H9Y 5DJ6 4GWM 7LFR 2QC1 6HN4 4JM0)],
                [run => 'composite_cov',   '-', qw(1NOK 2W7L 6Y4J 4XPS 3QPH)]],
  breakcomp => [[run => 'breakcomposite', '--breakcomposite', qw(1MND 6Z19 3OS3 5DJ6)]],
  singlerow => [[run => 'singlerow', '-', qw(2HLV 1G68 3TPK 4NBP 5FY4 6EJS 5YO3 6XNJ 6QWD 7K4T 6WJY 1QE0 112L 4EIG)]],
  dna       => [[run => 'dna', '--dnareceptor', qw(1AWC 5Z7D 7VP3 7O56 3W3C 1EEL 5IYG 3E44 4KGC 6PL7 5XF6 7OT6 7PEV)]],
  rna       => [[run => 'rna', '--dnareceptor', qw(4YVK 5Z1I 1C2Q 7LJ3 6EVJ 8CTL)]],
  altloc    => [[run => 'altloc_edge',  '-', qw(2H2W 5YVX 2B9X 3EHX 5RPE 7RPT 2HMA 3PHN 6Z19)],
                [run => 'altloc_multi', '-', qw(5QDZ 7NUK 4NBP 4YN3)]],
  inscode   => [[run => 'inscode',        '-', qw(1ANE 1XS7 209L 2HWM 1GOC 4HJ4 1PVT 1MRC 6DC4 5LPR 4NOC)],
                [run => 'inscode_altloc', '-', qw(2GP9 5BZD 3QEG 2AIQ)]],
  hetstd    => [[run => 'hetstd', '-', qw(1TYD 4BL6 4TVA 5JDW 5MQ5 3DNE 1D7K 3L87 2P17 1CSJ)]],
  intra     => [[run => 'intra_A',   '--intra A',    qw(171L 1JZB 5YAC 7WHN 5NED 1BE9)],
                [run => 'intra_A_v', '--intra A -v', qw(1JZB)]],
  regions   => [[run => 'regions_single', '--regions ({A:1-20},{A:60-80})', qw(171L)],
                [run => 'regions_pair',   '--regions ({A:1-20},{B:1-20})',  qw(1BE9 1COS)],
                [run => 'regions_list',   '--regions [({A:1-20},{A:60-80}),({A:30-40})]', qw(171L)]],
  peptides  => [[run => 'pep_B',       '--peptides B',         qw(1BE9 1J2X)],
                [run => 'chains_AB',   '--chains [[A],[B]]',   qw(1BE9 1COS)],
                [run => 'chains_AC_B', '--chains [[A,C],[B]]', qw(1COS)],
                [run => 'chains_A_BC', '--chains [[A],[B,C]]', qw(1COS)]],
  large     => [[run => 'large',     '-',             qw(7UWK 8D6Q 7A93 5TAT 7LJ3)],
                [run => 'large_dna', '--dnareceptor', qw(6EVJ 7LJ3)]],
  selfcons  => [[run => 'selfcons_fetch', '-', qw(1BE9 1COS 5DJ6 3H9Y 1C7K)]],
  negative  => [[refuse => 'neg_multimodel',    '-', qw(1D9M 1ARK 2KOD)],
                [refuse => 'neg_gt26_asyms',    '-', qw(1F52 1MNF 6NDH 7SBR 4LNO 6WD6)],
                [refuse => 'neg_gt26_dna',      '--dnareceptor', qw(5X8P 7ELH 7UT1 6RWE)],
                [refuse => 'neg_multichar',     '-', qw(6TMQ 7BGX 7KV4 8A3K 5TCU 6VZJ 6J40)],
                [refuse => 'neg_nohydro',       '--nohydro', qw(1BE9)],
                [refuse => 'neg_keepmod',       '--keepmod', qw(1BE9)],
                [refuse => 'neg_altlocation',   '--altlocation', qw(1BE9)],
                [refuse => 'neg_unknown_chain', '--chains [[A],[Q]]', qw(1BE9)],
                [refuse => 'neg_region_typo',   '--regions ({Q:1-20})', qw(1BE9)],
                [refuse => 'neg_intra_none',    '--intra Q', qw(1BE9)]],
);
my @ORDER = qw(baseline composite breakcomp singlerow dna rna altloc inscode
               hetstd intra regions peptides large selfcons negative);
my %HEAVY = (large => 1);
my @SELFCONS_IDS = qw(1BE9 1COS 5DJ6 3H9Y 1C7K);

if ($list) { print "$_\n" for @ORDER; exit 0; }
my @want = @ARGV ? @ARGV : @ORDER;
for (@want) { die "unknown group: $_ (try --list)\n" unless $GROUPS{$_}; }

# -------------------------------------------------------------- preflight
for my $t (qw(compare_routes.py triage_routes.py)) {
    die "ERROR: $TOOLS/$t not found (run from the repository root)\n" unless -f "$TOOLS/$t";
}
if (system($PY, '-c', 'import lxml.etree, gemmi, openbabel') != 0) {
    die "ERROR: $PY cannot import lxml, gemmi and openbabel\n";
}
system('parallel', '--version') == 0 or die "ERROR: GNU parallel not found\n";
make_path($ROOT);

my (@normal, @heavy);
for my $g (@want) {
    for my $set (@{ $GROUPS{$g} }) {
        my ($mode, $name, $args, @ids) = @$set;
        push @{ $HEAVY{$g} ? \@heavy : \@normal }, [$mode, $name, $args, $_] for @ids;
    }
}

# ------------------------------------------------------------ run queues
open my $SUM, '>', "$ROOT/summary.txt" or die "$ROOT/summary.txt: $!";
select((select($SUM), $| = 1)[0]);   # autoflush the summary file
$| = 1;

sub run_queue {
    my ($name, $jobs, $n) = @_;
    return unless @$jobs;
    my $tsv = "$ROOT/$name.tsv";
    open my $fh, '>', $tsv or die "$tsv: $!";
    print $fh join("\t", @$_), "\n" for @$jobs;
    close $fh;
    my @cmd = ('parallel', '--colsep', "\t", '-j', $n, '--keep-order',
               '--joblog', "$ROOT/$name.joblog",
               $^X, $0, '--worker', '--root', $ROOT, '--tools', $TOOLS, '--py', $PY,
               '--', '{1}', '{2}', '{3}', '{4}', '::::', $tsv);
    open my $ph, '-|', @cmd or die "cannot start parallel: $!";
    while (my $line = <$ph>) { print $line; print $SUM $line; }
    close $ph;
}

printf "== %d normal jobs (-j %d), %d heavy jobs (-j %d)\n",
       scalar @normal, $o{jobs}, scalar @heavy, $o{'jobs-large'};
my $t0 = time();
run_queue('jobs',       \@normal, $o{jobs});
run_queue('jobs_large', \@heavy,  $o{'jobs-large'});

if (grep { $_ eq 'selfcons' } @want) {     # phase 2: needs the CIFs fetched above
    run_queue('selfcons', [ map { ['selfcons', $_, '-', '-'] } @SELFCONS_IDS ], $o{jobs});
}
close $SUM;

# ----------------------------------------------------------------- totals
my ($ok, $bad) = (0, 0);
open my $in, '<', "$ROOT/summary.txt" or die "$ROOT/summary.txt: $!";
while (<$in>) {
    if (m{
            \b(?: FAILED | CRASH | UNEXPECTED )\b   # whole words only (\b = word boundary)
          | skipped                                 # selfcons comparison that could not run
          | no\ cif                                 # selfcons input file missing
        }x) { $bad++ } else { $ok++ }
}
close $in;
printf "\n== done in %.0f s; ok=%d bad=%d; summary: %s/summary.txt\n", time() - $t0, $ok, $bad, $ROOT;
print "== joblogs: $ROOT/*.joblog (non-zero Exitval means a worker died)\n";
exit($bad ? 1 : 0);

