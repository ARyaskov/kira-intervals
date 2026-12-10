# Source this file to complete commands and option names in Bash.
_kira_intervals() {
    local current="${COMP_WORDS[COMP_CWORD]}"
    local command="${COMP_WORDS[1]}"
    if ((COMP_CWORD == 1)); then
        local names="intersect merge subtract complement closest window coverage genomecov sort cluster multiinter unionbedg map jaccard slop flank shift makewindows shuffle random sample groupby expand bamtobed bedtobam getfasta maskfasta nuc multicov index query validate convert stats inspect batch explain --help --version"
        mapfile -t COMPREPLY < <(compgen -W "$names" -- "$current")
    elif [[ "$current" == -* ]]; then
        local options
        options=$(command kira-intervals "$command" --help 2>/dev/null |
            awk '/^(Value options|Switches|Shared):/ { for (i=1; i<=NF; i++) if ($i ~ /^-/) print $i }')
        mapfile -t COMPREPLY < <(compgen -W "$options --help" -- "$current")
    else
        mapfile -t COMPREPLY < <(compgen -f -- "$current")
    fi
}
complete -F _kira_intervals kira-intervals
