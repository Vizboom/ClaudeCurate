"""Invite-only access: sign in with an identity provider (OIDC), then check the email against a list.

Configured in .streamlit/secrets.toml (see secrets.toml.example):

    [auth]                      # Streamlit's built-in OIDC login
    redirect_uri = "https://<your-app>/oauth2callback"
    cookie_secret = "<long random string>"
    client_id = "..."
    client_secret = "..."
    server_metadata_url = "https://<provider>/.well-known/openid-configuration"

    [access]
    allowed_emails = ["curator@example.org"]   # the invite list
    allowed_domains = []                        # optional: everyone at a domain, e.g. ["example.org"]

For local development only, CLAUDECURATE_AUTH=off skips sign-in.
"""

from __future__ import annotations

import os

import streamlit as st


def _secrets_section(name: str) -> dict:
    try:
        return dict(st.secrets.get(name, {}))
    except Exception:  # no secrets file at all
        return {}


def invite_list() -> tuple[set[str], set[str]]:
    access = _secrets_section("access")
    emails = {e.strip().lower() for e in access.get("allowed_emails", []) if e.strip()}
    emails |= {e.strip().lower() for e in os.environ.get("CLAUDECURATE_ALLOWED_EMAILS", "").split(",") if e.strip()}
    domains = {d.strip().lower().lstrip("@") for d in access.get("allowed_domains", []) if d.strip()}
    return emails, domains


def is_invited(email: str | None, emails: set[str], domains: set[str]) -> bool:
    if not email:
        return False
    email = email.strip().lower()
    return email in emails or email.rsplit("@", 1)[-1] in domains


def require_invited_user() -> str | None:
    """Stop the page unless the visitor is signed in with an invited, verified email. Returns the email."""
    if os.environ.get("CLAUDECURATE_AUTH", "").lower() == "off":
        st.sidebar.warning("Sign-in is switched off (CLAUDECURATE_AUTH=off). Use only on your own computer.")
        return None

    if not _secrets_section("auth"):
        st.error("Sign-in is not configured, so the app is locked. Add an [auth] section and an invite list to "
                 ".streamlit/secrets.toml (see secrets.toml.example in the repository).")
        st.stop()
    emails, domains = invite_list()
    if not emails and not domains:
        st.error("The invite list is empty, so nobody can use the app. Add emails under [access] allowed_emails.")
        st.stop()

    provider = _secrets_section("access").get("provider")  # only needed when several providers are configured
    if not st.user.is_logged_in:
        st.title("🧬 ClaudeCurate")
        st.markdown("Access is by invitation. Sign in with the email address you were invited with.")
        if st.query_params:
            st.query_params.clear()
        # Opened from a curation link: sign-in cannot carry it through. Wipe it in the browser and say so.
        from .link import SIGNIN_JS
        st.components.v2.component("claudecurate_link_signin", js=SIGNIN_JS)(key="link_signin")
        st.button("Sign in", type="primary", on_click=st.login, args=(provider,) if provider else ())
        st.stop()

    email = st.user.get("email")
    verified = st.user.get("email_verified", True)  # absent for some providers; Google and Auth0 send it
    if verified is False or not is_invited(email, emails, domains):
        st.title("🧬 ClaudeCurate")
        st.error(f"{email or 'This account'} has not been invited to use this app."
                 if verified is not False else "Your email address has not been verified with the sign-in provider.")
        st.button("Sign out", on_click=st.logout)
        st.stop()
    return email
