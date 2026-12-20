/*
 * On/off params, read the same way however they were given.
 *
 * In a config file `run_repeats = false` is a boolean, but on the command line
 * `--run_repeats false` reaches the script as the string "false", which Groovy
 * treats as true: the reference workflow then ran RepeatMasker it was told to
 * skip (klone, 2026-12-20). Every on/off param is read through flag() instead
 * of being tested directly, and anything that is not clearly on or off stops
 * the run rather than being guessed at.
 */

def flag(String name) {
    def v = params[name]
    if (v == null || v instanceof Boolean) return v as boolean
    def s = v.toString().trim().toLowerCase()
    if (s in ['true', 'yes', 'on', '1']) return true
    if (s in ['false', 'no', 'off', '0', '']) return false
    error "params.${name} must be true or false, not '${v}'"
}
