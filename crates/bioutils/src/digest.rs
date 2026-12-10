//! Binary digests with printable encodings.

use std::{fmt, ops::Deref};

use base64::{
    Engine,
    engine::general_purpose::{STANDARD, URL_SAFE},
};

/// An owned binary digest. Its display form is padded URL-safe Base64.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Digest(Vec<u8>);

impl Digest {
    pub fn new(bytes: impl Into<Vec<u8>>) -> Self {
        Self(bytes.into())
    }

    pub fn as_bytes(&self) -> &[u8] {
        &self.0
    }

    pub fn as_base64(&self) -> String {
        STANDARD.encode(self.as_bytes())
    }

    pub fn from_base64(encoded: &str) -> Result<Self, base64::DecodeError> {
        STANDARD.decode(encoded).map(Self)
    }

    pub fn as_base64url(&self) -> String {
        URL_SAFE.encode(self.as_bytes())
    }

    pub fn from_base64url(encoded: &str) -> Result<Self, base64::DecodeError> {
        URL_SAFE.decode(encoded).map(Self)
    }

    /// Alias for [Self::as_base64url].
    pub fn as_base64us(&self) -> String {
        self.as_base64url()
    }

    /// Alias for [Self::from_base64url].
    pub fn from_base64us(encoded: &str) -> Result<Self, base64::DecodeError> {
        Self::from_base64url(encoded)
    }

    pub fn as_hex(&self) -> String {
        hex::encode(self.as_bytes())
    }

    pub fn from_hex(encoded: &str) -> Result<Self, hex::FromHexError> {
        hex::decode(encoded).map(Self)
    }
}

impl Deref for Digest {
    type Target = [u8];

    fn deref(&self) -> &Self::Target {
        self.as_bytes()
    }
}

impl AsRef<[u8]> for Digest {
    fn as_ref(&self) -> &[u8] {
        self.as_bytes()
    }
}

impl fmt::Display for Digest {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.as_base64url())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_digest_example() {
        let empty_sha512 = "cf83e1357eefb8bdf1542850d66d8007d620e4050b5715dc83f4a921d36ce9ce47d0d13c5d85f2b0ff8318d2877eec2f63b931bd47417a81a538327af927da3e";
        let encoded = "z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXcg_SpIdNs6c5H0NE8XYXysP-DGNKHfuwvY7kxvUdBeoGlODJ6-SfaPg==";
        let digest = Digest::from_hex(empty_sha512).unwrap();
        assert_eq!(digest.len(), 64);
        assert_eq!(digest.to_string(), encoded);
        assert_eq!(digest.as_base64url(), encoded);
        assert_eq!(digest.as_hex(), empty_sha512);
        assert_eq!(
            Digest::new(&digest[..24]).to_string(),
            "z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc"
        );
        assert_eq!(Digest::from_base64(&digest.as_base64()), Ok(digest.clone()));
        assert_eq!(Digest::from_base64url(encoded), Ok(digest.clone()));
        assert_eq!(digest.as_base64us(), encoded);
        assert_eq!(Digest::from_base64us(encoded), Ok(digest));
    }

    #[test]
    fn encoding_alphabets_and_validation() {
        let digest = Digest::new(vec![0xfb, 0xff]);
        assert_eq!(digest.as_base64(), "+/8=");
        assert_eq!(digest.as_base64url(), "-_8=");
        assert_eq!(Digest::from_hex("FBFF"), Ok(digest));
        assert_eq!(Digest::from_base64("").unwrap().as_bytes(), b"");
        assert!(Digest::from_base64("!").is_err());
        assert!(Digest::from_base64url("-_8").is_err());
        assert!(Digest::from_hex("f").is_err());
        assert!(Digest::from_hex("zz").is_err());
    }
}
