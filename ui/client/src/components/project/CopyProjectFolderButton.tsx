import { ContentCopy } from '@mui/icons-material';
import { IconButton, Tooltip } from '@mui/material';
import { useEffect, useState } from 'react';
import { pushError } from '../../io/snackbar';

// An icon button that copies the project folder path.
export const CopyProjectFolderButton = ({
  path,
}: {
  path: string,
}) => {
  const [copied, setCopied] = useState(false);

  useEffect(() => {
    if (!copied) return;
    const timer = setTimeout(() => setCopied(false), 2000);
    return () => clearTimeout(timer);
  }, [copied]);

  const copyPath = async () => {
    // Browsers remove the clipboard on plain http from another machine.
    if (!navigator.clipboard) {
      pushError('Copy path failed: the browser allows copying only over https or localhost');
      return;
    }
    // The browser may refuse the write, and the user has to know.
    try {
      await navigator.clipboard.writeText(path);
      setCopied(true);
    } catch (e) {
      console.error('[CopyProjectFolderButton] copy failed:', e);
      pushError('Copy path failed');
    }
  };

  let hint = 'Click to copy';
  if (copied) {
    hint = 'Copied!';
  }

  return (
    <Tooltip title={<>Project folder: {path}<br />{hint}</>}>
      <IconButton size="small" sx={{ p: 0.25 }} aria-label="Copy project folder path" onClick={copyPath}>
        <ContentCopy sx={{ fontSize: 14 }} />
      </IconButton>
    </Tooltip>
  );
};
