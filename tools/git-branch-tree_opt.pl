#!/usr/bin/env perl

use strict;
use warnings;
use Getopt::Long;

my $remote;
my $local = 0;
my $all   = 0;
my $show_sha = 0;

GetOptions(
    'remote=s' => \$remote,
    'local'    => \$local,
    'all'      => \$all,
    'sha'      => \$show_sha,
) or die "Usage: $0 [--remote origin | --local | --all] [--sha]\n";

# Positional remote argument, e.g. ./git-branch-tree.pl origin
$remote //= shift @ARGV if @ARGV;

# Select refs
my @refspecs;

if ($all) {
    @refspecs = ('refs/heads', 'refs/remotes');
}
elsif ($local) {
    @refspecs = ('refs/heads');
}
elsif (defined $remote) {
    @refspecs = ("refs/remotes/$remote");
}
else {
    # Default: local branches
    @refspecs = ('refs/heads');
}

my @refs = `git for-each-ref --format='%(refname:short) %(objectname)' @refspecs`;

chomp @refs;

my %branches;

for my $line (@refs) {
    my ($name, $sha) = split /\s+/, $line, 2;

    next unless $name && $sha;
    next if $name =~ /\/HEAD$/;

    $branches{$name} = $sha;
}

die "No branches found.\n" unless %branches;

sub is_ancestor {
    my ($a, $b) = @_;

    system('git', 'merge-base', '--is-ancestor', $a, $b);

    return $? == 0;
}

my %parent;

for my $child (sort keys %branches) {
    my $child_sha = $branches{$child};

    my @candidates;

    for my $candidate (sort keys %branches) {
        next if $candidate eq $child;

        my $parent_sha = $branches{$candidate};

        next if $parent_sha eq $child_sha;
        next unless is_ancestor($parent_sha, $child_sha);

        my $distance = `git rev-list --count $parent_sha..$child_sha`;
        chomp $distance;

        push @candidates, [$candidate, $distance];
    }

    if (@candidates) {
        @candidates = sort {
            $a->[1] <=> $b->[1] or $a->[0] cmp $b->[0]
        } @candidates;

        $parent{$child} = $candidates[0][0];
    }
}

my %children;

for my $branch (keys %branches) {
    push @{$children{$parent{$branch} // ''}}, $branch;
}

sub print_tree {
    my ($parent, $prefix) = @_;

    my @items = sort @{$children{$parent} // []};

    for my $i (0 .. $#items) {
        my $branch = $items[$i];
        my $last = $i == $#items;

        print $prefix, ($last ? "└── " : "├── "), $branch;

        if ($show_sha) {
            print " (", substr($branches{$branch}, 0, 8), ")";
        }

        print "\n";

        print_tree(
            $branch,
            $prefix . ($last ? "    " : "│   ")
        );
    }
}

print_tree('', '');
