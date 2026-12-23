# The logo of realm

The realm logo, using ASCII or Unicode characters. Use
[cli::ansi_strip](https://cli.r-lib.org/reference/ansi_strip.html) to
remove ANSI styling.

## Usage

``` r
realm_logo(unicode = cli::is_utf8_output())
```

## Arguments

- unicode:

  Unicode symbols on UTF-8 platforms. Default is
  [cli::is_utf8_output](https://cli.r-lib.org/reference/is_utf8_output.html).

## Value

A character vector with class `realm_logo`.

## Examples

``` r
realm_logo()
#>       ⬢         .        ⬡       ⬢     .
#>          ________  ____ _/ /___ ___
#>         / ___/ _ \/ __ `/ / __ `__ \
#>        / /  /  __/ /_/ / / / / / / /
#>       /_/   \___/\__,_/_/_/ /_/ /_/
#>       ⬡         ⬢        .       ⬡     ⬢
```
