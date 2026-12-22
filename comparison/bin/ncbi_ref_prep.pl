#!/usr/bin/env perl
# Genome and gene models in the form funannotate annotate needs.
#
#   ncbi_ref_prep.pl fasta <genomic.fna> <out.fa> <out.seqmap.tsv>
#       Sequence names of at most 16 characters (without the ".N" version if longer), no organelle sequences.
#       seqmap columns: original name, new name or DROPPED, length, reason.
#
#   ncbi_ref_prep.pl gff <in.gff3> <seqmap.tsv> > <out.gff3> 2> <summary>
#       gene -> mRNA|tRNA|rRNA -> exon/CDS with the attributes ID and Parent, and the product of tRNA and rRNA.
#       Dropped: pseudogenes, mRNAs without CDS, tRNA/rRNA without product, other features, dropped sequences.
use strict;
use warnings;

my $MAX_NAME = 16;
my %USAGE = (
    fasta => "usage: $0 fasta <fna> <out.fa> <map.tsv>\n",
    gff   => "usage: $0 gff <gff3> <map.tsv>\n",
);
my %IS_TRANSCRIPT = map { $_ => 1 } qw(mRNA tRNA rRNA);

my $mode = shift @ARGV // '';
die $USAGE{fasta}, $USAGE{gff} unless $USAGE{$mode};
if ($mode eq 'fasta') {
    die $USAGE{fasta} unless @ARGV == 3;
    prepare_fasta(@ARGV);
}
else {
    die $USAGE{gff} unless @ARGV == 2;
    prepare_gff(@ARGV);
}

sub prepare_fasta {
    my ($fna, $out, $map) = @_;
    open my $in,     '<', $fna or die "$fna: $!\n";
    open my $out_fh, '>', $out or die "$out: $!\n";
    open my $map_fh, '>', $map or die "$map: $!\n";

    my %seen;
    my ($original, $name, $reason, $length);
    my $write_map_row = sub {
        print $map_fh join("\t", $original, $name, $length, $reason), "\n" if defined $original;
    };

    while (my $line = <$in>) {
        if ($line =~ /^>(\S+)\s*(.*)/) {
            my ($id, $description) = ($1, $2);
            $write_map_row->();
            ($original, $name, $reason, $length) = ($id, $id, 'kept', 0);
            if ($description =~ /mitochondri|chloroplast|plastid/i) {
                ($name, $reason) = ('DROPPED', 'organelle');
                next;
            }
            if (length($name) > $MAX_NAME) {
                $name =~ s/\.\d+$//;
                $reason = 'version suffix removed';
            }
            die "sequence name still longer than $MAX_NAME characters: $original\n" if length($name) > $MAX_NAME;
            die "duplicate sequence name after renaming: $name\n" if $seen{$name}++;
            print $out_fh ">$name\n";
        }
        elsif (defined $name) {
            (my $sequence = $line) =~ s/\s+//g;
            $length += length $sequence;
            print $out_fh $line unless $name eq 'DROPPED';
        }
    }
    $write_map_row->();
}

sub prepare_gff {
    my ($gff, $map) = @_;
    my $new_name = read_seqmap($map);
    my ($features, $type_of, $has_cds) = read_features($gff, $new_name);

    # transcripts to keep, and their genes
    my (%keep_transcript, %keep_gene, %count);
    for my $feature (@$features) {
        my ($type, $id, $parents) = @$feature{qw(type id parents)};
        next unless $IS_TRANSCRIPT{$type} && defined $id && @$parents == 1;
        my $gene = $parents->[0];
        if (($type_of->{$gene} // '') ne 'gene') {
            $count{"$type not under a gene"}++;
        }
        elsif ($type eq 'mRNA' && !$has_cds->{$id}) {
            $count{'mRNA without CDS'}++;
        }
        elsif ($type ne 'mRNA' && !defined $feature->{product}) {
            $count{"$type without product"}++;
        }
        else {
            $keep_transcript{$id} = 1;
            $keep_gene{$gene}     = 1;
        }
    }
    check_id_collisions(keys %keep_transcript, keys %keep_gene);

    print "##gff-version 3\n";
    my $n_parts = 0;
    for my $feature (@$features) {
        my ($type, $id, $parents) = @$feature{qw(type id parents)};
        if ($type eq 'gene') {
            next unless defined $id && $keep_gene{$id};
            print_feature($feature, 'ID=' . clean_id($id));
            $count{gene}++;
        }
        elsif ($IS_TRANSCRIPT{$type}) {
            next unless defined $id && $keep_transcript{$id};
            my $attributes = 'ID=' . clean_id($id) . ';Parent=' . clean_id($parents->[0]);
            $attributes .= ";product=$feature->{product}" if $type ne 'mRNA';
            print_feature($feature, $attributes);
            $count{$type}++;
        }
        else {
            for my $parent (grep { $keep_transcript{$_} } @$parents) {
                $n_parts++;
                print_feature($feature, 'ID=' . lc($type) . "_$n_parts;Parent=" . clean_id($parent));
            }
        }
    }

    print STDERR "$_\t$count{$_}\n" for sort keys %count;
    die "no protein-coding gene models left after filtering\n" unless $count{mRNA};
}

# original -> new sequence name
sub read_seqmap {
    my ($map) = @_;
    my %new_name;
    open my $fh, '<', $map or die "$map: $!\n";
    while (my $line = <$fh>) {
        chomp $line;
        my ($original, $name) = split /\t/, $line;
        $new_name{$original} = $name;
    }
    return \%new_name;
}

# features of the gene models, type of every gene and transcript ID, transcripts with a CDS
sub read_features {
    my ($gff, $new_name) = @_;
    my (@features, %type_of, %has_cds);
    open my $fh, '<', $gff or die "$gff: $!\n";
    while (my $line = <$fh>) {
        next if $line =~ /^#/ || $line !~ /\t/;
        chomp $line;
        my @columns = split /\t/, $line, 9;
        my $type = $columns[2];
        next unless $type =~ /^(gene|mRNA|tRNA|rRNA|exon|CDS)$/;

        my $name = $new_name->{$columns[0]};
        die "sequence $columns[0] is in the GFF but not in the FASTA\n" unless defined $name;
        next if $name eq 'DROPPED';
        $columns[0] = $name;

        my $id      = attribute($columns[8], 'ID');
        my $parent  = attribute($columns[8], 'Parent');
        my @parents = defined $parent ? split(/,/, $parent) : ();
        $type_of{$id} = $type if defined $id && $type !~ /^(exon|CDS)$/;
        if ($type eq 'CDS') {
            $has_cds{$_} = 1 for @parents;
        }
        push @features, {
            columns => [@columns[0 .. 7]],
            type    => $type,
            id      => $id,
            parents => \@parents,
            product => attribute($columns[8], 'product'),
        };
    }
    return (\@features, \%type_of, \%has_cds);
}

sub attribute {
    my ($text, $key) = @_;
    return $text =~ /(?:^|;)$key=([^;]+)/ ? $1 : undef;
}

sub print_feature {
    my ($feature, $attributes) = @_;
    print join("\t", @{ $feature->{columns} }, $attributes), "\n";
}

sub clean_id {
    my ($id) = @_;
    $id =~ s/[^A-Za-z0-9._-]/_/g;
    return $id;
}

sub check_id_collisions {
    my %original;
    for my $id (@_) {
        my $clean = clean_id($id);
        die "IDs collide after sanitising: $id and $original{$clean}\n"
            if exists $original{$clean} && $original{$clean} ne $id;
        $original{$clean} = $id;
    }
}
