# Host-specific configuration

Keep cluster, Docker, scheduler, and local MultiQC overrides here. These files
are intentionally separate from portable workflow parameters and examples.

Do not commit absolute production data paths to shared configuration files.
The checked-in Docker config intentionally contains only the unconfined
seccomp setting; add site-specific storage mounts in a local, ignored override.
