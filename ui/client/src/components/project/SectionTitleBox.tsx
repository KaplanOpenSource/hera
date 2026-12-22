import { alpha, Stack, Typography } from "@mui/material";
import { ReactNode } from "react";

// A section title in a tinted box with a left accent border; start goes before the title, children after.
export const SectionTitleBox = ({
  title,
  start,
  onTitleClick,
  children,
}: {
  title: ReactNode,
  start?: ReactNode,
  onTitleClick?: () => void,
  children?: ReactNode,
}) => {
  let titleCursor = 'default';
  if (onTitleClick) {
    titleCursor = 'pointer';
  }

  return (
    <Stack
      direction="row"
      alignItems="center"
      spacing={0.5}
      sx={{
        width: '100%',
        px: 0.75,
        py: 0.25,
        borderRadius: 1,
        borderLeft: 3,
        borderColor: 'primary.main',
        bgcolor: theme => alpha(theme.palette.primary.main, 0.08),
      }}
    >
      {start}
      <Typography
        variant="overline"
        onClick={onTitleClick}
        sx={{ color: 'text.secondary', fontWeight: 600, letterSpacing: 1, lineHeight: 2, cursor: titleCursor, userSelect: 'none' }}
      >
        {title}
      </Typography>
      {children}
    </Stack>
  );
};
