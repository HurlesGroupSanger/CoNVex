/*
    swa.c -- Smith-Waterman island detection for CoNVex, a reimplementation of swarray 0.2
    (exec/swa_lin64, exec/swa_osx; no source available)

    For the probes of one chromosome region, each value x is converted to a per-probe score

        score = g*(x - b) - p*MAD

    where g is 1 for gains and -1 for losses (-g), b is the baseline (the median by default, or -b),
    p is the tuning parameter (-p) and MAD is the median absolute deviation from the median. The
    islands, i.e. runs of consecutive probes with the maximum positive sum of scores, are then
    reported one by one: the best island is found (Smith-Waterman, the cumulative score is reset to
    zero whenever it drops below zero), its probes are set to zero, and the search is repeated.

    Differences from the original swarray, which can be restored with -o:

      1. The original "median" was the middle value of the unsorted values, i.e. the value of the
         probe(s) in the middle of the region. The median is now calculated from sorted values.
         This affects both the baseline and the MAD, which was calculated as the deviation from
         the middle value.
      2. The original subtracted the median without applying the sign, scoring g*x - m - p*MAD, i.e.
         losses were measured relative to -m. The score is now g*(x - b) - p*MAD.
      3. The original calculated the threshold p*MAD + m in single precision, now double is used.

    Changes in both modes, the results differ only for invalid inputs and for -s/-e set to 0 or
    given alone:

      - the baseline can be given explicitly with -b (new option)
      - -s and -e are applied independently and 0 is a valid coordinate. The original applied the
        region only when both were given and non-zero, e.g. "-s 0 -e 1000" analysed the whole
        chromosome. CoNVex is not affected, SWCNV passes the coordinates of the first and the last
        probe of each chromosome arm
      - the input is checked: invalid numbers, missing columns, empty lines or unsorted coordinates
        are reported as errors, the original silently read invalid numbers as 0 (e.g. "1e+06" as 1)
        or crashed
      - coordinates are printed in full, the original truncated them to 32-bit integers
*/

#include <stdio.h>
#include <stdlib.h>
#include <stdarg.h>
#include <string.h>
#include <errno.h>
#include <math.h>
#include <unistd.h>

#define SWA_VERSION "0.3"
#define MAX_ISLANDS 1000    // the same limit as in the original

typedef struct
{
    double score;
    int beg, len;       // index of the first probe and the number of probes
}
island_t;

typedef struct
{
    char *fname, *chr;
    int col, sign, verbose, original;
    long beg, end;
    int has_beg, has_end, has_baseline;
    double param, cutoff, baseline;

    int n, m;           // number of probes and allocated size
    long *pos;
    double *val;
}
args_t;

static void error(const char *format, ...)
{
    va_list ap;
    va_start(ap, format);
    vfprintf(stderr, format, ap);
    va_end(ap);
    exit(1);
}

static void usage(FILE *fp)
{
    fprintf(fp,
        "\n"
        "About:   Smith-Waterman detection of gains and losses, swarray version " SWA_VERSION "\n"
        "Usage:   swa [OPTIONS] -f FILE -c CHR -r COL -g 1|-1\n"
        "Options:\n"
        "   -b FLOAT      The baseline the values are measured from [the median of the region]\n"
        "   -c CHR        The chromosome to analyse, must match the first column of the input\n"
        "   -e COORD      The last coordinate to include\n"
        "   -f FILE       Tab-delimited input FILE: chr, coord, values(1), values(2), ...\n"
        "                   the coordinates must be sorted\n"
        "   -g 1|-1       Detect gains (1) or losses (-1)\n"
        "   -o            Use the original swarray 0.2 logic (see the header of swa.c), cannot be\n"
        "                   combined with -b\n"
        "   -p FLOAT      The tuning parameter, p*MAD is subtracted from each probe [0.02]\n"
        "   -r COL        The column with the values, 1-based, greater than 2\n"
        "   -s COORD      The first coordinate to include\n"
        "   -t FLOAT      Report only islands with score greater than this cutoff [0]\n"
        "   -v            Verbose output to stderr\n"
        "   -h            This help message\n"
        "Output:\n"
        "   Chr, Start, End, NumProbes, Score; Start and End are the coordinates of the first and the\n"
        "   last probe of the island\n"
        "Examples:\n"
        "   # Losses in a region of chr1, the EW scores in the column 8 of a GAM file, with the original\n"
        "   # swarray 0.2 logic; gives the same output as exec/swa_lin64 with the same options minus -o\n"
        "   swa -f gam.txt -c 1 -s 143200000 -e 248900000 -r 8 -p 2 -g -1 -o\n"
        "\n"
        "   # The same with the new logic, the scores measured from 0 instead of the median of the region\n"
        "   swa -f gam.txt -c 1 -s 143200000 -e 248900000 -r 8 -p 2 -g -1 -b 0\n"
        "\n");
}

static long parse_long(const char *str, const char *what)
{
    char *end;
    errno = 0;
    long val = strtol(str, &end, 10);
    if ( errno || end==str || *end ) error("Could not parse %s: \"%s\"\n", what, str);
    return val;
}

static double parse_double(const char *str, const char *what)
{
    char *end;
    errno = 0;
    double val = strtod(str, &end);
    if ( errno || end==str || *end || !isfinite(val) ) error("Could not parse %s: \"%s\"\n", what, str);
    return val;
}

// Returns a pointer to the 1-based column icol of a tab-delimited line, or NULL if there are fewer
// columns. The column ends with a tab or the end of the string.
static char *get_column(char *line, int icol)
{
    while ( --icol > 0 )
    {
        line = strchr(line, '\t');
        if ( !line ) return NULL;
        line++;
    }
    return line;
}

static void read_data(args_t *args)
{
    FILE *fp = fopen(args->fname, "r");
    if ( !fp ) error("%s: %s\n", args->fname, strerror(errno));

    char *line = NULL;
    size_t mline = 0;
    ssize_t len;
    int iline = 0, chr_len = strlen(args->chr);
    while ( (len = getline(&line, &mline, fp)) >= 0 )
    {
        iline++;
        while ( len>0 && (line[len-1]=='\n' || line[len-1]=='\r') ) line[--len] = 0;
        if ( !len ) error("Empty line %d in %s\n", iline, args->fname);  // the original crashed

        if ( strncmp(line, args->chr, chr_len) || line[chr_len]!='\t' ) continue;    // a different chromosome

        char *pos_str = get_column(line, 2), *val_str = get_column(line, args->col);
        if ( !pos_str || !val_str ) error("Line %d in %s has fewer than %d columns\n", iline, args->fname, args->col);
        *strchr(pos_str, '\t') = 0;     // pos_str is followed by at least one more column
        char *tab = strchr(val_str, '\t');
        if ( tab ) *tab = 0;

        // ORIGINAL: invalid numbers were read as 0 (atol, atof), e.g. "1e+06" as 1
        long pos = parse_long(pos_str, "the coordinate");
        double val = parse_double(val_str, "the value");

        // ORIGINAL: the region was applied only when both -s and -e were given and non-zero
        if ( args->has_beg && pos < args->beg ) continue;
        if ( args->has_end && pos > args->end ) continue;

        // ORIGINAL: unsorted coordinates were accepted, islands could be reported with Start > End
        if ( args->n && pos < args->pos[args->n-1] )
            error("The coordinates are not sorted on line %d in %s: %ld after %ld\n", iline, args->fname, pos, args->pos[args->n-1]);

        if ( args->n == args->m )
        {
            args->m = args->m ? 2*args->m : 1024;
            args->pos = realloc(args->pos, sizeof(*args->pos)*args->m);
            args->val = realloc(args->val, sizeof(*args->val)*args->m);
            if ( !args->pos || !args->val ) error("Could not allocate memory\n");
        }
        args->pos[args->n] = pos;
        args->val[args->n] = val;
        args->n++;
    }
    if ( ferror(fp) ) error("Error reading %s: %s\n", args->fname, strerror(errno));
    free(line);
    fclose(fp);
}

static int cmp_double(const void *aptr, const void *bptr)
{
    double a = *(const double*)aptr, b = *(const double*)bptr;
    if ( a < b ) return -1;
    if ( a > b ) return 1;
    return 0;
}

// The middle value, or the mean of the two middle values. The array must be sorted to obtain the
// median, the original did not sort it.
static double middle_value(const double *val, int n)
{
    if ( n % 2 ) return val[(n-1)/2];
    return (val[n/2-1] + val[n/2]) / 2;
}

static double median(const double *val, int n, int sort)
{
    if ( !sort ) return middle_value(val, n);   // ORIGINAL: the values were not sorted
    double *tmp = malloc(sizeof(*tmp)*n);
    if ( !tmp ) error("Could not allocate memory\n");
    memcpy(tmp, val, sizeof(*tmp)*n);
    qsort(tmp, n, sizeof(*tmp), cmp_double);
    double med = middle_value(tmp, n);
    free(tmp);
    return med;
}

// The median absolute deviation from the given centre
static double median_abs_dev(const double *val, int n, double centre)
{
    double *dev = malloc(sizeof(*dev)*n);
    if ( !dev ) error("Could not allocate memory\n");
    int i;
    for (i=0; i<n; i++) dev[i] = fabs(val[i] - centre);
    double mad = median(dev, n, 1);     // the original sorted the deviations
    free(dev);
    return mad;
}

// The best island: the first maximum of the cumulative score, which is reset to zero whenever it
// drops to or below zero. The island starts after the last reset before the maximum.
static island_t top_island(const double *score, int n)
{
    island_t island = { 0, 0, 0 };
    double sum = 0;
    int i, last_zero = -1;
    for (i=0; i<n; i++)
    {
        sum += score[i];
        if ( sum <= 0 ) { sum = 0; last_zero = i; }
        if ( sum > island.score )
        {
            island.score = sum;
            island.beg = last_zero + 1;
            island.len = i - last_zero;
        }
    }
    return island;
}

int main(int argc, char **argv)
{
    args_t *args = calloc(1, sizeof(args_t));
    args->param = 0.02;

    int c;
    opterr = 0;
    while ( (c = getopt(argc, argv, "f:c:s:e:r:p:g:b:t:ovh")) != -1 )
    {
        switch (c)
        {
            case 'f': args->fname = optarg; break;
            case 'c': args->chr = optarg; break;
            case 's': args->beg = parse_long(optarg, "-s"); args->has_beg = 1; break;
            case 'e': args->end = parse_long(optarg, "-e"); args->has_end = 1; break;
            case 'r': args->col = parse_long(optarg, "-r"); break;
            case 'p': args->param = parse_double(optarg, "-p"); break;
            case 'g': args->sign = parse_long(optarg, "-g"); break;
            case 'b': args->baseline = parse_double(optarg, "-b"); args->has_baseline = 1; break;
            case 't': args->cutoff = parse_double(optarg, "-t"); break;
            case 'o': args->original = 1; break;
            case 'v': args->verbose = 1; break;
            case 'h': usage(stdout); return 0;
            default: usage(stderr); error("Unrecognised option: -%c\n", optopt);
        }
    }
    if ( argc==1 ) { usage(stdout); return 0; }
    if ( optind != argc ) error("Unexpected argument: %s\n", argv[optind]);
    if ( !args->fname ) error("Filename not specified (use the -f option)\n");
    if ( !args->chr ) error("Chromosome name not specified (use the -c option)\n");
    if ( args->col < 3 ) error("The value column must be given with -r and be greater than 2, columns 1 and 2 contain chr and coord\n");
    if ( args->sign!=1 && args->sign!=-1 ) error("The sign (-g option) must be set to either -1 or 1\n");
    if ( args->original && args->has_baseline ) error("The options -o and -b cannot be combined\n");

    read_data(args);
    // The original failed with "File load failed" also when no probes were found
    if ( !args->n ) error("No probes found on %s%s\n", args->chr, args->has_beg || args->has_end ? " in the region given by -s and -e" : "");

    // Convert the values to per-probe scores
    int i, n = args->n;
    double *score = args->val;
    double med = median(args->val, n, !args->original);
    double mad = median_abs_dev(args->val, n, med);
    if ( args->verbose )
    {
        fprintf(stderr, "Analysing %d probes.\n", n);
        fprintf(stderr, "Median : %g\n", med);
        fprintf(stderr, "Median Absolute Deviation : %g\n", mad);
    }
    if ( args->original )
    {
        // ORIGINAL: g*x - m - p*MAD, the threshold p*MAD + m calculated in single precision
        float thr_p = args->param, thr_mad = mad, thr_med = med;
        float thr = thr_p * thr_mad;
        thr = thr + thr_med;
        for (i=0; i<n; i++) score[i] = score[i]*args->sign - (double)thr;
    }
    else
    {
        double base = args->has_baseline ? args->baseline : med;
        if ( args->verbose ) fprintf(stderr, "Baseline : %g\n", base);
        for (i=0; i<n; i++) score[i] = args->sign*(score[i] - base) - args->param*mad;
    }

    // Find the islands, the best first, and set the scores of their probes to zero
    island_t *islands = malloc(sizeof(*islands)*MAX_ISLANDS);
    if ( !islands ) error("Could not allocate memory\n");
    int nislands = 0;
    while ( nislands < MAX_ISLANDS )
    {
        island_t island = top_island(score, n);
        if ( island.score <= 0 ) break;
        islands[nislands++] = island;
        for (i=0; i<island.len; i++) score[island.beg+i] = 0;
    }

    // Print the results. The header is printed even if no island passes the cutoff, as in the original
    double cutoff = args->original ? (double)(float)args->cutoff : args->cutoff;
    if ( !nislands ) printf("No results to print\n");
    else
    {
        printf("Chr\tStart\tEnd\tNumProbes\tScore\n");
        for (i=0; i<nislands; i++)
        {
            island_t *isl = &islands[i];
            if ( isl->score <= cutoff ) continue;
            // ORIGINAL: the coordinates were printed with %d, i.e. truncated to 32-bit integers
            printf("%s\t%6ld\t%7ld\t%d\t%7.4f\n", args->chr, args->pos[isl->beg], args->pos[isl->beg+isl->len-1], isl->len, isl->score);
        }
    }
    if ( fflush(stdout) || ferror(stdout) ) error("Error writing the output: %s\n", strerror(errno));
    if ( args->verbose ) fprintf(stderr, "Done\n");

    free(islands);
    free(args->pos);
    free(args->val);
    free(args);
    return 0;
}
