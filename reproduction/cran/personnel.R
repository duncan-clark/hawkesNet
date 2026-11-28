# Resolve per-release maintainer, author and contributor records to person IDs.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
raw <- read.csv(args[1], colClasses = c('character', 'character', 'numeric',
                                       'character', 'character', 'character'))
person_env <- list2env(list(c = base::c, list = base::list, person = utils::person,
                            personList = utils::personList), parent = emptyenv())
allowed <- function(x) {
  if (is.call(x)) {
    if (!is.symbol(x[[1L]]) || !as.character(x[[1L]]) %in% ls(person_env)) return(FALSE)
    # A DESCRIPTION can leave an argument blank, as in person("A", "B", , "email").
    return(all(vapply(as.list(x)[-1L], function(v) identical(v, quote(expr = )) || allowed(v), FALSE)))
  }
  is.atomic(x) || is.null(x)
}
text_people <- function(text, split_authors = FALSE) {
  text <- gsub('[[:space:]]+', ' ', trimws(text))
  if (!nzchar(text)) return(list())
  entries <- if (split_authors) strsplit(text, ',[[:space:]]+(?![^[]*\\])|;[[:space:]]*|[[:space:]]+and[[:space:]]+', perl = TRUE)[[1]] else text
  Filter(Negate(is.null),lapply(entries, function(entry) {
    role <- regmatches(entry,regexpr('\\[[a-z, ]+\\]',entry))
    if(split_authors && length(role) && !grepl('\\b(aut|cre|ctb)\\b',role))return(NULL)
    email <- regmatches(entry, regexpr('<[^<>]+@[^<>]+>', entry))
    name <- trimws(gsub('(<[^<>]*>|\\[[^][]*\\]|\\([^()]*\\))', '', entry, perl = TRUE))
    list(name = name, email = gsub('[<>]', '', paste(email, collapse = '')))
  }))
}
read_personnel <- function(maintainer, author, structured) {
  maintainers <- text_people(maintainer)
  authors <- if (nzchar(structured)) tryCatch({
    code <- parse(text = structured)
    if (length(code) != 1L || !allowed(code[[1L]])) stop('Unsupported Authors@R expression')
    people <- eval(code, envir = person_env)
    if (!inherits(people, 'person')) stop('Expected person records')
    lapply(as.list(people), function(p) {
      roles <- p$role
      if (length(roles) && !any(roles %in% c('aut', 'cre', 'ctb'))) return(NULL)
      list(name = paste(c(p$given, p$family), collapse = ' '),
           email = paste(head(p$email, 1L), collapse = ''))
    })
  }, error = function(e) NULL) else NULL
  parsed <- !is.null(authors)
  if (!parsed) authors <- text_people(author,split_authors=TRUE)
  list(people = Filter(Negate(is.null), c(maintainers, authors)), parsed = parsed)
}

key <- with(raw, paste(maintainer, author, structured, sep = '\034'))
first <- !duplicated(key)
records <- raw[first, ]
personnel <- Map(read_personnel, records$maintainer, records$author, records$structured)
sets <- lapply(personnel, `[[`, 'people')
persons <- unlist(sets, recursive = FALSE)
name <- vapply(persons, `[[`, '', 'name')
email <- tolower(trimws(vapply(persons, `[[`, '', 'email')))
email[!grepl('^[^@[:space:]]+@[^@[:space:]]+$', email)] <- ''
name <- stringi::stri_trans_general(name, 'Any-Latin; Latin-ASCII')
name <- trimws(gsub('[^a-z0-9]+', ' ', tolower(name)))
name[!grepl(' ', name, fixed = TRUE) | nchar(name)>80L] <- ''
row <- rep(seq_along(sets), lengths(sets))
first_epoch <- tapply(raw$epoch,match(key,key[first]),min)
use <- nzchar(name) & nzchar(email) & first_epoch[as.character(row)] < 1704067200
evidence <- split(email[use], name[use])
known <- lapply(evidence, unique)
alias <- vapply(known, function(x) if (length(x) == 1L) x else '', '')
linked <- alias[match(name, names(alias))]
email[!nzchar(email) & !is.na(linked)] <- linked[!nzchar(email) & !is.na(linked)]
token <- ifelse(nzchar(email), paste0('e:', email),
                ifelse(nzchar(name) & is.na(linked), paste0('n:', name), NA_character_))
id <- match(token, unique(token[!is.na(token)]))
ids <- split(id, factor(row, levels = seq_along(sets)))
ids <- lapply(ids, function(x) sort(unique(x[!is.na(x)])))
lookup <- match(key, key[first])
raw$people <- ids[lookup]

# Store only changes in the latest published personnel of each package.
raw$bin <- as.integer(floor(raw$epoch / 600))
raw <- raw[order(raw$epoch, raw$package, seq_len(nrow(raw))), ]
latest <- !duplicated(raw[c('package','bin')], fromLast = TRUE)
raw <- raw[latest, ]
signature <- vapply(raw$people, paste, '', collapse = ',')
previous <- ave(seq_len(nrow(raw)), raw$package, FUN = function(i) c(NA_integer_, head(i, -1L)))
changed <- is.na(previous) | signature != signature[previous]
history <- raw[changed, c('bin', 'package', 'people')]
saveRDS(history, args[2])
cat('Release metadata records:', length(lookup), '\n')
cat('Unique records with structured personnel:', sum(vapply(personnel, `[[`, FALSE, 'parsed')), 'of', length(personnel), '\n')
cat('Dated bins with at least one resolved person:', sum(lengths(raw$people) > 0L), 'of', nrow(raw), '\n')
cat('Personnel changes including initial listings:', nrow(history), '\n')
