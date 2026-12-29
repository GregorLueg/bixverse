# Code style, the version for humans

Let's be honest: your agent will write most of the code, and it has already
read [AGENTS.md](/AGENTS.md) and the style guides for
[R](/.claude/skills/r-style/SKILL.md) and
[Rust](/.claude/skills/rust-style/SKILL.md). Those are the actual rules. If it
hasn't read them, tell it to.

This page is for the carbon-based contributors. You have a smaller context
window, so here is the short version.

## The one rule

**Keep it Simple, Stupid (KISS)**

Every code base has a complexity budget. We'd like to spend ours on making
things fast and memory-efficient, not on 8 layers of abstraction between you and
the function with the bug. When in doubt, consult the meme:

<img src="/man/figures/stop_abstracting.png" width="350" height="504" alt="stop abstracting">

## The other rules, and why

1. **Document everything** with [roxygen2](https://roxygen2.r-lib.org). R is
   dynamically typed. Without docs, nobody knows what goes in or comes out.
2. **Assert every input** with
   [checkmate](https://mllg.github.io/checkmate/). An informative error beats
   a debug session that ends with "oh, I passed the wrong thing".
3. **Heavy computation goes to Rust**, because Rust goes **brrrrrr**. The
   algorithms live in [bixverse-rs](https://github.com/bixverse/bixverse-rs),
   so that is the repo to work on for those. No Rust? Open an issue or a PR
   with what you have.
4. **[data.table](https://github.com/Rdatatable/data.table) over tibble.**
   _"Yeah, but I like dplyr and the tidyverse."_ We get it... But the point of
   the bixverse is to be fast.
5. **No new R dependencies** if you can avoid it. We make up for it with lots
   and lots of Rust dependencies. (Joke, but also not a joke.)
6. **[purrr](https://purrr.tidyverse.org) over the apply family.** `map_lgl()`
   tells you what you get back, `unlist(lapply())` is a surprise. And for the
   love of God, don't assume that parallel is faster. Measure it.
7. **S7 for the user-facing classes, S3 for small result objects, R6 for
   encapsulated state.** Or no class at all, functions are great.
8. **Test it** with [tinytest](https://github.com/markvanderloo/tinytest). If
   your method exists in another package, compare against that package. If a
   nasty bug cost you an afternoon, it has earned its own test.
9. **Format with [air](https://posit-dev.github.io/air/formatter.html)**, 80
   columns. There is a pre-commit set up, so you don't have to think about it.

_Make It Work, Make It Right, Make It Fast._ In that order.

## On AI contributions

Very welcome, we make heavy use of LLMs ourselves. But you are the one opening
the PR, so read it first. You should be able to explain what it does and why it
belongs here. Unread slop gets closed without comment, and above a certain
number of emojis, eyebrows will go up.
