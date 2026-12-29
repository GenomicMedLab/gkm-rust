use serde::{Deserialize, de::DeserializeOwned};
use std::{
    fs,
    path::{Path, PathBuf},
};

#[derive(Deserialize)]
struct Manifest {
    tests: Vec<Entry>,
}

#[derive(Deserialize)]
struct Entry {
    test_file: PathBuf,
    schema: String,
    definition: String,
    #[serde(default, rename = "shouldValidationFail")]
    invalid: bool,
}

pub struct SchemaTestCase {
    pub namespace: String,
    pub definition: String,
    pub path: PathBuf,
    pub input: serde_json::Value,
    pub expected_valid: bool,
}

impl SchemaTestCase {
    pub fn check<T: DeserializeOwned>(&self) -> Result<(), String> {
        match (
            self.expected_valid,
            serde_json::from_value::<T>(self.input.clone()),
        ) {
            (true, Err(e)) => Err(format!("expected valid, got {e}")),
            (false, Ok(_)) => Err("expected invalid, but deserialization succeeded".into()),
            _ => Ok(()),
        }
    }
}

fn read<T: DeserializeOwned>(path: &Path) -> T {
    let bytes = fs::read(path)
        .unwrap_or_else(|e| panic!("{}: {e}. Run git submodule update --init", path.display()));
    serde_yaml_ng::from_slice(&bytes).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn load(repo: &str, negative: bool) -> Vec<SchemaTestCase> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../schemas")
        .join(repo);
    let (manifest, examples) = if negative {
        ("tests/test_invalid_definitions.yaml", "examples/invalid")
    } else {
        ("tests/test_definitions.yaml", "examples")
    };
    let manifest = root.join(manifest);
    let data: Manifest = read(&manifest);
    assert!(
        !data.tests.is_empty(),
        "Empty manifest: {}",
        manifest.display()
    );
    data.tests
        .into_iter()
        .map(|entry| {
            let path = root.join(examples).join(entry.test_file);
            SchemaTestCase {
                namespace: entry.schema,
                definition: entry.definition,
                input: read(&path),
                path,
                expected_valid: !negative && !entry.invalid,
            }
        })
        .collect()
}

pub fn gkm_core() -> Vec<SchemaTestCase> {
    let mut cases = load("gkm-core", false);
    cases.extend(load("gkm-core", true));
    cases
}

pub fn vrs() -> Vec<SchemaTestCase> {
    load("vrs", false)
}

pub fn run(cases: Vec<SchemaTestCase>, check: impl Fn(&SchemaTestCase) -> Result<(), String>) {
    let mut errors = Vec::new();
    for case in cases {
        if let Err(e) = check(&case) {
            errors.push(format!(
                "{}:{} ({}): {e}",
                case.namespace,
                case.definition,
                case.path.display()
            ));
        }
    }
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}

/// Check the staged gitlink as well as the release tag, including annotated tags.
pub fn assert_release(repo: &str, version: &str) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let relative = format!("schemas/{repo}");
    let path = root.join(&relative);
    assert!(
        path.join(".git").exists(),
        "Missing {relative}. Run git submodule update --init"
    );
    let git = |dir: &Path, args: &[&str]| {
        let output = std::process::Command::new("git")
            .current_dir(dir)
            .args(args)
            .output()
            .expect("Failed to execute git");
        assert!(
            output.status.success(),
            "{repo}: git {args:?} failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap().trim().to_owned()
    };
    let pin = git(&root, &["rev-parse", "--verify", &format!(":{relative}")]);
    let head = git(&path, &["rev-parse", "HEAD"]);
    assert_eq!(
        head, pin,
        "{relative} differs from the Git index. Run git submodule update --init or stage the intended upgrade"
    );
    let tags = git(&path, &["tag", "--points-at", "HEAD"]);
    assert!(
        tags.lines().any(|tag| tag == version),
        "{relative} at {head} requires tag {version}, found {tags:?}. Run git -C {relative} fetch --tags origin"
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pinned_manifest_counts() {
        for (cases, valid, invalid) in [(gkm_core(), 6, 7), (vrs(), 21, 8)] {
            assert_eq!(cases.iter().filter(|c| c.expected_valid).count(), valid);
            assert_eq!(cases.iter().filter(|c| !c.expected_valid).count(), invalid);
        }
    }

    #[test]
    #[should_panic(expected = "git submodule update --init")]
    fn missing_fixture_reports_checkout_command() {
        read::<Manifest>(Path::new("missing-schema-fixture.yaml"));
    }

    #[test]
    #[should_panic(expected = "test:Unknown (example.yaml): unregistered schema definition")]
    fn reports_unknown_definition_even_for_negative_cases() {
        let case = SchemaTestCase {
            namespace: "test".into(),
            definition: "Unknown".into(),
            path: "example.yaml".into(),
            input: serde_json::Value::Null,
            expected_valid: false,
        };
        run(vec![case], |_| Err("unregistered schema definition".into()));
    }
}
