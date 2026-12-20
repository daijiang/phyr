# Not in

This function will return elements of x not in y

## Usage

``` r
x %nin% y
```

## Arguments

- x:

  A vector.

- y:

  A vector.

## Value

A vector.

## Examples

``` r
c("a", "b", "z") %nin% letters[1:3]
#> [1] FALSE FALSE  TRUE
```
