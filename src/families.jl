function _read_ref_fams()
    return YAML.load_file(projectdir("models/families.yml"))
end
ref_families = _read_ref_fams()

let _ref_families = _read_ref_fams()
    global get_ref_families() = _ref_families
end
